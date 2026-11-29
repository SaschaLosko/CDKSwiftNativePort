import Foundation
#if canImport(CoreGraphics)
    import CoreGraphics
#endif

/// Swift counterpart of CDK's InChI-to-structure adapter.
public final class CDKInChIToStructure {
    private let input: String
    private var molecule: Molecule?
    private(set) var status: CDKInChIStatus = .success
    private(set) var message: String = ""

    public init(inchi: String) {
        self.input = inchi

        do {
            let result = try CDKInChIParser.parse(inchi: inchi)
            molecule = result.molecule
            if !result.ignoredLayers.isEmpty {
                status = .warning
                let list = result.ignoredLayers.map(String.init).sorted().joined(separator: ", ")
                message = "Parsed InChI core layers; ignored unsupported layers: \(list)."
            }
            if !result.ignoredTokens.isEmpty {
                status = .warning
                let tokenSummary = result.ignoredTokens.prefix(5).joined(separator: ", ")
                if message.isEmpty {
                    message = "Parsed with partial fidelity; ignored tokens: \(tokenSummary)."
                } else {
                    message += " Ignored tokens: \(tokenSummary)."
                }
            }
        } catch {
            status = .error
            message = (error as? LocalizedError)?.errorDescription ?? error.localizedDescription
        }
    }

    public func getStatus() -> CDKInChIStatus {
        status
    }

    public func getMessage() -> String {
        message
    }

    public func getAtomContainer() throws -> Molecule {
        guard let molecule else {
            throw ChemError.parseFailed(message.isEmpty ? "Could not parse InChI: \(input)" : message)
        }
        return molecule
    }
}

private struct CDKInChIParseResult {
    let molecule: Molecule
    let ignoredLayers: Set<Character>
    let ignoredTokens: [String]
}

private struct InChIEdgeKey: Hashable {
    let a: Int
    let b: Int

    init(_ u: Int, _ v: Int) {
        a = min(u, v)
        b = max(u, v)
    }
}

private struct InChIMobileHydrogenGroup {
    let count: Int
    let candidateAtoms: [Int]
}

private struct InChIHydrogenLayerResult {
    var fixedByAtom: [Int: Int]
    var mobileGroups: [InChIMobileHydrogenGroup]
    var ignoredTokens: [String]
}

private struct InChIIsotopeLayerResult {
    var massNumberByAtom: [Int: Int]
    var deuteriumByAtom: [Int: Int]
    var tritiumByAtom: [Int: Int]
    var standaloneDeuteriumCount: Int
    var standaloneTritiumCount: Int
    var ignoredTokens: [String]
}

private enum CDKInChIParser {
    static func parse(inchi: String) throws -> CDKInChIParseResult {
        let trimmed = inchi.trimmingCharacters(in: .whitespacesAndNewlines)
        guard !trimmed.isEmpty else { throw ChemError.emptyInput }
        guard trimmed.hasPrefix("InChI=") else {
            throw ChemError.parseFailed("Input is not an InChI string (missing 'InChI=' prefix).")
        }

        let payload = String(trimmed.dropFirst("InChI=".count))
        let parts = payload.split(separator: "/", omittingEmptySubsequences: false).map(String.init)
        guard parts.count >= 2 else {
            throw ChemError.parseFailed("InChI is missing required version/formula layers.")
        }
        guard parts[0].hasPrefix("1") else {
            throw ChemError.unsupported("Only InChI version 1.x is supported in this Swift CDK port.")
        }

        let formulaLayer: String
        let layerSegments: ArraySlice<String>
        if isLayerSegment(parts[1]) {
            formulaLayer = ""
            layerSegments = parts.dropFirst(1)
        } else {
            formulaLayer = parts[1]
            layerSegments = parts.dropFirst(2)
        }

        var layers: [Character: String] = [:]
        var isotopeHydrogenLayerParts: [String] = []
        var previousKey: Character?
        for segment in layerSegments {
            guard let key = segment.first else { continue }
            let content = String(segment.dropFirst())
            if key == "h", previousKey == "i" {
                isotopeHydrogenLayerParts.append(content)
                previousKey = key
                continue
            }
            if let existing = layers[key], !existing.isEmpty {
                layers[key] = existing + ";" + content
            } else {
                layers[key] = content
            }
            previousKey = key
        }

        let heavyElements = try parseHeavyAtomSequence(fromFormula: formulaLayer)
        let hydrogenOnlyAtomCount = try parseHydrogenOnlyAtomCount(fromFormula: formulaLayer)
        let inferredStandaloneHydrogenCount = countStandaloneIsotopeHydrogens(in: isotopeHydrogenLayerParts)

        let atomElements: [String]
        if !heavyElements.isEmpty {
            atomElements = heavyElements
        } else if hydrogenOnlyAtomCount > 0 {
            atomElements = Array(repeating: "H", count: hydrogenOnlyAtomCount)
        } else if inferredStandaloneHydrogenCount > 0 {
            guard inferredStandaloneHydrogenCount <= maximumFormulaAtomCount else {
                throw ChemError.parseFailed(
                    "The InChI isotope layer exceeds the InChI limit of \(maximumFormulaAtomCount) atoms.")
            }
            atomElements = Array(repeating: "H", count: inferredStandaloneHydrogenCount)
        } else {
            throw ChemError.parseFailed("InChI formula does not contain heavy atoms supported by this parser.")
        }

        var atoms: [Atom] = []
        atoms.reserveCapacity(atomElements.count)
        for (idx, element) in atomElements.enumerated() {
            atoms.append(Atom(id: idx + 1, element: element, position: .zero))
        }

        let atomCount = atoms.count
        let connectivityLayer = layers["c"] ?? ""
        let edges = try parseConnectivityLayer(connectivityLayer, atomCount: atomCount)

        var bonds: [Bond] = []
        bonds.reserveCapacity(edges.count)
        let sortedEdges = edges.sorted { lhs, rhs in
            if lhs.a != rhs.a { return lhs.a < rhs.a }
            return lhs.b < rhs.b
        }
        for (idx, edge) in sortedEdges.enumerated() {
            bonds.append(Bond(id: idx + 1, a1: edge.a, a2: edge.b, order: .single))
        }

        var molecule = Molecule(name: "InChI", atoms: atoms, bonds: bonds)

        var ignoredTokens: [String] = []

        let hydrogenInfo = parseHydrogenLayer(layers["h"], atomCount: atomCount)
        ignoredTokens.append(contentsOf: hydrogenInfo.ignoredTokens)

        let isotopeInfo = parseIsotopeLayer(
            layers["i"],
            isotopeHydrogenLayer: isotopeHydrogenLayerParts,
            atomCount: atomCount,
            atoms: molecule.atoms)
        ignoredTokens.append(contentsOf: isotopeInfo.ignoredTokens)

        applyIsotopeAssignments(isotopeInfo.massNumberByAtom, to: &molecule)

        let chargeInfo = parseChargeLayer(layers["q"])
        if !chargeInfo.ignoredTokens.isEmpty {
            ignoredTokens.append(contentsOf: chargeInfo.ignoredTokens)
        }
        applyChargeDistribution(chargeInfo.componentCharges, to: &molecule)

        let protonInfo = parseProtonLayer(layers["p"])
        if !protonInfo.ignoredTokens.isEmpty {
            ignoredTokens.append(contentsOf: protonInfo.ignoredTokens)
        }

        var hydrogenByAtom = hydrogenInfo.fixedByAtom
        for (atomID, count) in isotopeInfo.deuteriumByAtom where count > 0 {
            hydrogenByAtom[atomID, default: 0] += count
        }
        for (atomID, count) in isotopeInfo.tritiumByAtom where count > 0 {
            hydrogenByAtom[atomID, default: 0] += count
        }
        applyProtonLayerAdjustment(protonInfo.delta, to: &molecule, hydrogenByAtom: &hydrogenByAtom)
        distributeMobileHydrogens(hydrogenInfo.mobileGroups, in: molecule, hydrogenByAtom: &hydrogenByAtom)
        materializeHydrogenOnlyBondsIfNeeded(
            in: &molecule,
            hydrogenByAtom: hydrogenByAtom,
            isotopeInfo: isotopeInfo)

        assignInferredBondOrders(to: &molecule, hydrogenByAtom: hydrogenByAtom)
        let doubleBondStereoInfo = parseDoubleBondStereoLayer(layers["b"], in: &molecule)
        ignoredTokens.append(contentsOf: doubleBondStereoInfo.ignoredTokens)
        applyTetrahedralLayer(layers: layers, to: &molecule)
        if layers["b"] != nil {
            ignoredTokens.append(contentsOf: try CDKInChIStereoDecoder.apply(inchi: trimmed, to: &molecule))
        } else {
            // As Java CDK's InChIToStructure does, take bond orders, hydrogens,
            // charges and ordered stereo neighbors from the reference library's
            // reconstruction; the layer parser's own Kekulé and mobile-hydrogen
            // assignment differs for many heteroaromatic systems and salts.
            // Without the library result the parsed structure stands.
            var decoded = molecule
            if let ignored = try? CDKInChIStereoDecoder.apply(inchi: trimmed, to: &decoded) {
                molecule = decoded
                ignoredTokens.append(contentsOf: ignored)
            }
        }
        molecule = Depiction2DGenerator.generate(for: molecule)
        molecule.coordinatesAreGenerated = true
        molecule.assignWedgeHashFromChiralCenters()
        molecule = CDKInChIRoundTripCache.annotating(molecule, source: trimmed)

        let supportedKeys: Set<Character> = ["c", "h", "t", "m", "s", "q", "i", "p", "b"]
        var ignoredLayers: Set<Character> = []
        for key in layers.keys where !supportedKeys.contains(key) {
            ignoredLayers.insert(key)
        }

        return CDKInChIParseResult(
            molecule: molecule,
            ignoredLayers: ignoredLayers,
            ignoredTokens: Array(Set(ignoredTokens)).sorted()
        )
    }

    private static func isLayerSegment(_ segment: String) -> Bool {
        guard let key = segment.first else { return false }
        return key.isLowercase && ["c", "h", "q", "p", "i", "b", "t", "m", "s", "f", "r"].contains(key)
    }

    /// The InChI library's own atom limit. A formula above it cannot come from a valid
    /// identifier, and expanding it would allocate one atom per count.
    static let maximumFormulaAtomCount = 32_766

    private static func parseHeavyAtomSequence(fromFormula formula: String) throws -> [String] {
        try parseFormulaElements(formula).filter { symbol in
            let upper = symbol.uppercased()
            return upper != "H" && upper != "D" && upper != "T"
        }
    }

    private static func parseHydrogenOnlyAtomCount(fromFormula formula: String) throws -> Int {
        let elements = try parseFormulaElements(formula)
        guard !elements.isEmpty else { return 0 }
        return elements.allSatisfy { $0.uppercased() == "H" || $0.uppercased() == "D" || $0.uppercased() == "T" }
            ? elements.count : 0
    }

    private static func parseFormulaElements(_ formula: String) throws -> [String] {
        let normalized = formula.trimmingCharacters(in: .whitespacesAndNewlines)
        guard !normalized.isEmpty else { return [] }

        let pattern = "(\\d+)?([A-Z][A-Za-z0-9+-]*)"
        let regex = try? NSRegularExpression(pattern: pattern)
        let nsRange = NSRange(normalized.startIndex..<normalized.endIndex, in: normalized)

        var out: [String] = []
        var exceedsLimit = false
        regex?.enumerateMatches(in: normalized, options: [], range: nsRange) { match, _, stop in
            guard let match,
                let componentRange = Range(match.range(at: 2), in: normalized)
            else {
                return
            }

            let multiplierRange = Range(match.range(at: 1), in: normalized)
            // Digits that overflow `Int` count as too many; the atom limit rejects them.
            let multiplier = multiplierRange.map { Int(normalized[$0]) ?? Int.max } ?? 1
            let component = String(normalized[componentRange])
                .replacingOccurrences(of: "+", with: "")
                .replacingOccurrences(of: "-", with: "")
                .replacingOccurrences(of: ";", with: "")

            let counts = expandFormulaComponent(component)
            guard !counts.isEmpty else { return }
            let componentAtoms = counts.reduce(0) { total, entry in
                let sum = total.addingReportingOverflow(entry.count)
                return sum.overflow ? Int.max : sum.partialValue
            }
            let added = componentAtoms.multipliedReportingOverflow(by: multiplier)
            guard !added.overflow, out.count + added.partialValue <= maximumFormulaAtomCount else {
                exceedsLimit = true
                stop.pointee = true
                return
            }
            for _ in 0..<multiplier {
                for entry in counts {
                    out.append(contentsOf: repeatElement(entry.symbol, count: entry.count))
                }
            }
        }
        if exceedsLimit {
            throw ChemError.parseFailed(
                "The InChI formula exceeds the InChI limit of \(maximumFormulaAtomCount) atoms.")
        }
        return out
    }

    private static func expandFormulaComponent(_ component: String) -> [(symbol: String, count: Int)] {
        let pattern = "([A-Z][a-z]?)(\\d*)"
        let regex = try? NSRegularExpression(pattern: pattern)
        let nsRange = NSRange(component.startIndex..<component.endIndex, in: component)

        var out: [(symbol: String, count: Int)] = []
        regex?.enumerateMatches(in: component, options: [], range: nsRange) { match, _, _ in
            guard let match,
                let symbolRange = Range(match.range(at: 1), in: component),
                let countRange = Range(match.range(at: 2), in: component)
            else {
                return
            }

            let symbol = String(component[symbolRange])
            let countToken = String(component[countRange])
            out.append((symbol, countToken.isEmpty ? 1 : max(1, Int(countToken) ?? Int.max)))
        }
        return out
    }

    private static func countStandaloneIsotopeHydrogens(in parts: [String]) -> Int {
        parts.reduce(into: 0) { total, part in
            if let counts = parseIsotopeHydrogenCounts(part) {
                total = saturatingSum(total, saturatingSum(counts.deuterium, counts.tritium))
            }
        }
    }

    private static func parseConnectivityLayer(_ layer: String, atomCount: Int) throws -> Set<InChIEdgeKey> {
        guard !layer.isEmpty else { return [] }

        var edges: Set<InChIEdgeKey> = []
        var idx = layer.startIndex
        var current: Int?
        var stack: [Int] = []

        while idx < layer.endIndex {
            let ch = layer[idx]

            if ch.isWhitespace {
                idx = layer.index(after: idx)
                continue
            }

            if ch.isNumber {
                let atomIndex = parseInteger(layer, from: &idx)
                guard atomIndex >= 1, atomIndex <= atomCount else {
                    throw ChemError.parseFailed(
                        "InChI connectivity references atom \(atomIndex) outside formula range 1...\(atomCount).")
                }
                if let cur = current, cur != atomIndex {
                    edges.insert(InChIEdgeKey(cur, atomIndex))
                }
                current = atomIndex
                continue
            }

            switch ch {
            case "-", ".":
                break
            case "(":
                guard let cur = current else {
                    throw ChemError.parseFailed("Malformed InChI connectivity branch near '('.")
                }
                stack.append(cur)
            case ")":
                guard let branchRoot = stack.popLast() else {
                    throw ChemError.parseFailed("Unbalanced InChI connectivity parentheses.")
                }
                current = branchRoot
            case ",":
                current = stack.last
            case ";":
                stack.removeAll()
                current = nil
            case "*":
                // InChI repeated-connectivity marker. We parse the local path and ignore multiplicity
                // if present to keep structure extraction robust.
                break
            default:
                if !ch.isLetter {
                    throw ChemError.parseFailed("Unsupported token '\(ch)' in InChI connectivity layer.")
                }
            }

            idx = layer.index(after: idx)
        }

        return edges
    }

    private static func parseHydrogenLayer(_ layer: String?, atomCount: Int) -> InChIHydrogenLayerResult {
        guard let layer, !layer.isEmpty else {
            return InChIHydrogenLayerResult(fixedByAtom: [:], mobileGroups: [], ignoredTokens: [])
        }

        var fixedByAtom: [Int: Int] = [:]
        var mobileGroups: [InChIMobileHydrogenGroup] = []
        var ignoredTokens: [String] = []

        let tokens = splitTopLevel(layer, separators: [",", ";"])
        for rawToken in tokens {
            let token = rawToken.trimmingCharacters(in: .whitespaces)
            guard !token.isEmpty else { continue }

            if token.hasPrefix("(") && token.hasSuffix(")") {
                if let group = parseMobileHydrogenGroup(token, atomCount: atomCount) {
                    mobileGroups.append(group)
                } else {
                    ignoredTokens.append(token)
                }
                continue
            }

            if !parseFixedHydrogenToken(token, atomCount: atomCount, into: &fixedByAtom) {
                ignoredTokens.append(token)
            }
        }

        return InChIHydrogenLayerResult(
            fixedByAtom: fixedByAtom,
            mobileGroups: mobileGroups,
            ignoredTokens: ignoredTokens
        )
    }

    private static func parseFixedHydrogenToken(
        _ token: String,
        atomCount: Int,
        into hydrogenByAtom: inout [Int: Int]
    ) -> Bool {
        var normalizedToken = token
        var multiplier = 1
        if let star = normalizedToken.firstIndex(of: "*"),
            let prefix = boundedInt(normalizedToken[..<star]),
            prefix > 0
        {
            multiplier = prefix
            normalizedToken = String(normalizedToken[normalizedToken.index(after: star)...])
        }

        guard let hIndex = normalizedToken.firstIndex(where: { $0 == "H" || $0 == "D" || $0 == "T" }) else {
            // InChI allows "h1,2H2" where "1" implies one hydrogen.
            let atoms = parseAtomSpec(normalizedToken, atomCount: atomCount)
            guard !atoms.isEmpty else { return false }
            for atomID in atoms {
                hydrogenByAtom[atomID, default: 0] += multiplier
            }
            return true
        }

        let atomSpec = String(normalizedToken[..<hIndex])
        guard !atomSpec.isEmpty else { return false }

        let symbol = normalizedToken[hIndex]
        let remainder = String(normalizedToken[normalizedToken.index(after: hIndex)...])
        let count = parseLeadingInt(remainder) ?? 1
        guard count > 0 else { return false }

        let atoms = parseAtomSpec(atomSpec, atomCount: atomCount)
        guard !atoms.isEmpty else { return false }

        // D/T are still hydrogens for valence and depiction.
        _ = symbol
        if multiplier > 1, atoms.count == 1 {
            let startAtom: Int
            if atoms[0] == 1 {
                startAtom = max(1, (hydrogenByAtom.keys.max() ?? 0) + 1)
            } else {
                startAtom = atoms[0]
            }

            guard startAtom + multiplier - 1 <= atomCount else { return false }
            for atomID in startAtom..<(startAtom + multiplier) {
                hydrogenByAtom[atomID, default: 0] += count
            }
            return true
        }

        for atomID in atoms {
            hydrogenByAtom[atomID, default: 0] += count * multiplier
        }
        return true
    }

    private static func parseMobileHydrogenGroup(_ token: String, atomCount: Int) -> InChIMobileHydrogenGroup? {
        guard token.count >= 2 else { return nil }
        let inner = String(token.dropFirst().dropLast())
        let pieces = inner.split(separator: ",").map {
            $0.trimmingCharacters(in: .whitespaces)
        }
        guard pieces.count >= 2 else { return nil }

        let first = pieces[0]
        guard let hChar = first.first, hChar == "H" || hChar == "D" || hChar == "T" else {
            return nil
        }
        let count = parseLeadingInt(String(first.dropFirst())) ?? 1
        guard count > 0 else { return nil }

        let atomSpec = pieces.dropFirst().joined(separator: ",")
        let candidates = parseAtomSpec(atomSpec, atomCount: atomCount)
        guard !candidates.isEmpty else { return nil }

        return InChIMobileHydrogenGroup(count: count, candidateAtoms: candidates)
    }

    private static func parseIsotopeLayer(
        _ layer: String?,
        isotopeHydrogenLayer: [String],
        atomCount: Int,
        atoms: [Atom]
    ) -> InChIIsotopeLayerResult {
        if (layer == nil || layer?.isEmpty == true) && isotopeHydrogenLayer.isEmpty {
            return InChIIsotopeLayerResult(
                massNumberByAtom: [:],
                deuteriumByAtom: [:],
                tritiumByAtom: [:],
                standaloneDeuteriumCount: 0,
                standaloneTritiumCount: 0,
                ignoredTokens: [])
        }

        let atomByID = Dictionary(uniqueKeysWithValues: atoms.map { ($0.id, $0) })

        var massNumberByAtom: [Int: Int] = [:]
        var deuteriumByAtom: [Int: Int] = [:]
        var tritiumByAtom: [Int: Int] = [:]
        var standaloneDeuteriumCount = 0
        var standaloneTritiumCount = 0
        var ignoredTokens: [String] = []

        if let layer, !layer.isEmpty {
            let tokens = splitTopLevel(layer, separators: [",", ";"])
            for rawToken in tokens {
                let token = rawToken.trimmingCharacters(in: .whitespaces)
                guard !token.isEmpty else { continue }

                if let parsed = parseCombinedMassAndIsotopicHydrogenToken(token, atomCount: atomCount) {
                    for (atomID, shift) in parsed.massShifts {
                        guard let atom = atomByID[atomID], let base = baseMassNumber(for: atom.element) else {
                            continue
                        }
                        massNumberByAtom[atomID] = max(1, base + shift)
                    }
                    for atomID in parsed.atomIDs {
                        if parsed.deuteriumCount > 0 {
                            deuteriumByAtom[atomID, default: 0] += parsed.deuteriumCount
                        }
                        if parsed.tritiumCount > 0 {
                            tritiumByAtom[atomID, default: 0] += parsed.tritiumCount
                        }
                    }
                    continue
                }

                if let parsed = parseMassShiftToken(token, atomCount: atomCount) {
                    for (atomID, shift) in parsed {
                        guard let atom = atomByID[atomID], let base = baseMassNumber(for: atom.element) else {
                            continue
                        }
                        massNumberByAtom[atomID] = max(1, base + shift)
                    }
                    continue
                }

                if let parsed = parseIsotopicHydrogenToken(token, atomCount: atomCount) {
                    for atomID in parsed.atomIDs {
                        if parsed.deuteriumCount > 0 {
                            deuteriumByAtom[atomID, default: 0] += parsed.deuteriumCount
                        }
                        if parsed.tritiumCount > 0 {
                            tritiumByAtom[atomID, default: 0] += parsed.tritiumCount
                        }
                    }
                    continue
                }

                ignoredTokens.append(token)
            }
        }

        for rawToken in isotopeHydrogenLayer {
            let token = rawToken.trimmingCharacters(in: .whitespaces)
            guard !token.isEmpty else { continue }
            if let counts = parseIsotopeHydrogenCounts(token) {
                standaloneDeuteriumCount += counts.deuterium
                standaloneTritiumCount += counts.tritium
            } else {
                ignoredTokens.append(token)
            }
        }

        return InChIIsotopeLayerResult(
            massNumberByAtom: massNumberByAtom,
            deuteriumByAtom: deuteriumByAtom,
            tritiumByAtom: tritiumByAtom,
            standaloneDeuteriumCount: standaloneDeuteriumCount,
            standaloneTritiumCount: standaloneTritiumCount,
            ignoredTokens: ignoredTokens
        )
    }

    private static func parseMassShiftToken(_ token: String, atomCount: Int) -> [(Int, Int)]? {
        guard let signPos = token.dropFirst().firstIndex(where: { $0 == "+" || $0 == "-" }) else {
            return nil
        }

        let atomSpec = String(token[..<signPos])
        let shiftPart = String(token[signPos...])
        guard let shift = boundedInt(shiftPart) else { return nil }

        let atoms = parseAtomSpec(atomSpec, atomCount: atomCount)
        guard !atoms.isEmpty else { return nil }

        return atoms.map { ($0, shift) }
    }

    private static func parseCombinedMassAndIsotopicHydrogenToken(
        _ token: String,
        atomCount: Int
    )
        -> (massShifts: [(Int, Int)], atomIDs: [Int], deuteriumCount: Int, tritiumCount: Int)?
    {
        guard let marker = token.firstIndex(where: { $0 == "D" || $0 == "T" }),
            let signPos = token[..<marker].firstIndex(where: { $0 == "+" || $0 == "-" })
        else {
            return nil
        }

        let massToken = String(token[..<marker])
        guard let massShifts = parseMassShiftToken(massToken, atomCount: atomCount) else { return nil }

        let atomSpec = String(token[..<signPos])
        let atomIDs = parseAtomSpec(atomSpec, atomCount: atomCount)
        guard !atomIDs.isEmpty,
            let counts = parseIsotopeHydrogenCounts(String(token[marker...]))
        else {
            return nil
        }

        return (massShifts, atomIDs, counts.deuterium, counts.tritium)
    }

    private static func parseIsotopicHydrogenToken(
        _ token: String,
        atomCount: Int
    ) -> (atomIDs: [Int], deuteriumCount: Int, tritiumCount: Int)? {
        guard let marker = token.firstIndex(where: { $0 == "D" || $0 == "T" }) else {
            return nil
        }

        let atomSpec = String(token[..<marker])
        guard !atomSpec.isEmpty else { return nil }

        let atoms = parseAtomSpec(atomSpec, atomCount: atomCount)
        guard !atoms.isEmpty,
            let counts = parseIsotopeHydrogenCounts(String(token[marker...]))
        else {
            return nil
        }
        return (atoms, counts.deuterium, counts.tritium)
    }

    private static func saturatingSum(_ lhs: Int, _ rhs: Int) -> Int {
        let sum = lhs.addingReportingOverflow(rhs)
        return sum.overflow ? Int.max : sum.partialValue
    }

    private static func parseIsotopeHydrogenCounts(_ token: String) -> (deuterium: Int, tritium: Int)? {
        let clean = token.trimmingCharacters(in: .whitespacesAndNewlines)
        guard !clean.isEmpty else { return nil }

        var dCount = 0
        var tCount = 0
        var index = clean.startIndex
        while index < clean.endIndex {
            let symbol = clean[index]
            guard symbol == "D" || symbol == "T" else { return nil }
            index = clean.index(after: index)

            let digitStart = index
            while index < clean.endIndex, clean[index].isNumber {
                index = clean.index(after: index)
            }
            let magnitude = digitStart == index ? 1 : (boundedInt(clean[digitStart..<index]) ?? 1)
            // Saturate: untrusted counts must not trap on overflow.
            if symbol == "D" {
                dCount = saturatingSum(dCount, magnitude)
            } else {
                tCount = saturatingSum(tCount, magnitude)
            }
        }

        return (dCount, tCount)
    }

    private static func baseMassNumber(for element: String) -> Int? {
        switch element.uppercased() {
        case "H": return 1
        case "B": return 11
        case "C": return 12
        case "N": return 14
        case "O": return 16
        case "F": return 19
        case "P": return 31
        case "S": return 32
        case "CL": return 35
        case "BR": return 79
        case "I": return 127
        default: return nil
        }
    }

    private static func applyIsotopeAssignments(_ massByAtom: [Int: Int], to molecule: inout Molecule) {
        guard !massByAtom.isEmpty else { return }
        for idx in molecule.atoms.indices {
            let atomID = molecule.atoms[idx].id
            molecule.atoms[idx].isotopeMassNumber = massByAtom[atomID]
        }
    }

    private static func materializeHydrogenOnlyBondsIfNeeded(
        in molecule: inout Molecule,
        hydrogenByAtom: [Int: Int],
        isotopeInfo: InChIIsotopeLayerResult
    ) {
        guard molecule.atoms.allSatisfy({ $0.element.uppercased() == "H" }) else { return }

        if molecule.atomCount == 1 {
            if isotopeInfo.standaloneTritiumCount > 0 {
                molecule.atoms[0].isotopeMassNumber = 3
            } else if isotopeInfo.standaloneDeuteriumCount > 0 {
                molecule.atoms[0].isotopeMassNumber = 2
            }
            return
        }

        if molecule.atomCount == 2,
            molecule.bondCount == 0,
            (hydrogenByAtom[molecule.atoms[0].id] ?? 0) > 0
        {
            molecule.bonds.append(
                Bond(
                    id: 1,
                    a1: molecule.atoms[0].id,
                    a2: molecule.atoms[1].id,
                    order: .single))
        }

        assignHydrogenOnlyAttachedIsotopes(from: isotopeInfo.deuteriumByAtom, massNumber: 2, to: &molecule)
        assignHydrogenOnlyAttachedIsotopes(from: isotopeInfo.tritiumByAtom, massNumber: 3, to: &molecule)
    }

    private static func assignHydrogenOnlyAttachedIsotopes(
        from mapping: [Int: Int],
        massNumber: Int,
        to molecule: inout Molecule
    ) {
        guard molecule.atomCount == 2 else { return }
        let ids = molecule.atoms.map(\.id)
        for (anchorID, count) in mapping where count > 0 {
            let otherID = ids.first(where: { $0 != anchorID })
            guard let otherID,
                let otherIndex = molecule.atoms.firstIndex(where: { $0.id == otherID })
            else {
                continue
            }
            molecule.atoms[otherIndex].isotopeMassNumber = massNumber
        }
    }

    private struct InChIChargeLayerResult {
        var componentCharges: [Int]
        var ignoredTokens: [String]
    }

    private struct InChIProtonLayerResult {
        var delta: Int
        var ignoredTokens: [String]
    }

    private struct InChIDoubleBondLayerResult {
        var ignoredTokens: [String]
    }

    private static func parseChargeLayer(_ layer: String?) -> InChIChargeLayerResult {
        guard let layer, !layer.isEmpty else {
            return InChIChargeLayerResult(componentCharges: [], ignoredTokens: [])
        }

        var charges: [Int] = []
        var ignored: [String] = []

        let components = splitTopLevel(layer, separators: [";", ","])
        for rawToken in components {
            let token = rawToken.trimmingCharacters(in: .whitespaces)
            guard !token.isEmpty else { continue }

            if let values = parseComponentIntegerToken(token), !values.isEmpty {
                charges.append(contentsOf: values)
                continue
            }
            ignored.append(token)
        }

        return InChIChargeLayerResult(componentCharges: charges, ignoredTokens: ignored)
    }

    private static func parseProtonLayer(_ layer: String?) -> InChIProtonLayerResult {
        guard let layer, !layer.isEmpty else {
            return InChIProtonLayerResult(delta: 0, ignoredTokens: [])
        }

        var delta = 0
        var ignored: [String] = []
        let tokens = splitTopLevel(layer, separators: [";", ","])
        for raw in tokens {
            let token = raw.trimmingCharacters(in: .whitespaces)
            guard !token.isEmpty else { continue }

            if let values = parseComponentIntegerToken(token), !values.isEmpty {
                delta += values.reduce(0, +)
            } else if let scalar = parseSignedInteger(token) {
                delta += scalar
            } else {
                ignored.append(token)
            }
        }

        return InChIProtonLayerResult(delta: delta, ignoredTokens: ignored)
    }

    private static func parseDoubleBondStereoLayer(
        _ layer: String?,
        in molecule: inout Molecule
    ) -> InChIDoubleBondLayerResult {
        guard let layer, !layer.isEmpty else {
            return InChIDoubleBondLayerResult(ignoredTokens: [])
        }

        var ignored: [String] = []
        let tokens = splitTopLevel(layer, separators: [";", ","])
        for rawToken in tokens {
            let token = rawToken.trimmingCharacters(in: .whitespaces)
            guard !token.isEmpty else { continue }

            guard let pair = parseLeadingAtomPair(in: token) else {
                ignored.append(token)
                continue
            }
            guard
                let idx = molecule.bonds.firstIndex(where: { bond in
                    (bond.a1 == pair.0 && bond.a2 == pair.1) || (bond.a1 == pair.1 && bond.a2 == pair.0)
                })
            else {
                ignored.append(token)
                continue
            }
            molecule.bonds[idx].order = .double
            molecule.bonds[idx].stereo = .either
        }

        return InChIDoubleBondLayerResult(ignoredTokens: ignored)
    }

    private static func parseLeadingAtomPair(in token: String) -> (Int, Int)? {
        var values: [Int] = []
        var current = ""
        for ch in token {
            if ch.isNumber {
                current.append(ch)
                continue
            }
            if !current.isEmpty {
                if let value = boundedInt(current) {
                    values.append(value)
                    if values.count >= 2 { break }
                }
                current = ""
            }
        }
        if values.count < 2, !current.isEmpty, let value = boundedInt(current) {
            values.append(value)
        }
        guard values.count >= 2 else { return nil }
        return (values[0], values[1])
    }

    private static func parseComponentIntegerToken(_ token: String) -> [Int]? {
        var clean = token.trimmingCharacters(in: .whitespacesAndNewlines)
        if clean.hasPrefix("("), clean.hasSuffix(")"), clean.count >= 2 {
            clean.removeFirst()
            clean.removeLast()
            clean = clean.trimmingCharacters(in: .whitespacesAndNewlines)
        }
        guard !clean.isEmpty else { return nil }

        if let value = parseSignedInteger(clean) {
            return [value]
        }

        if let star = clean.firstIndex(of: "*") {
            let lhs = String(clean[..<star]).trimmingCharacters(in: .whitespaces)
            let rhs = String(clean[clean.index(after: star)...]).trimmingCharacters(in: .whitespaces)
            if let count = boundedInt(lhs), count > 0, let value = parseSignedInteger(rhs) {
                return Array(repeating: value, count: count)
            }
        }

        return nil
    }

    private static func applyProtonLayerAdjustment(
        _ protonDelta: Int,
        to molecule: inout Molecule,
        hydrogenByAtom: inout [Int: Int]
    ) {
        guard protonDelta != 0, !molecule.atoms.isEmpty else { return }

        var atomIndexByID: [Int: Int] = [:]
        for idx in molecule.atoms.indices {
            atomIndexByID[molecule.atoms[idx].id] = idx
        }

        func protonationScore(atomID: Int) -> Int {
            guard let atom = molecule.atom(id: atomID) else { return Int.min }
            let element = atom.element.uppercased()
            let currentH = hydrogenByAtom[atomID] ?? 0
            let bondOrderSum = molecule.bonds(forAtom: atomID).reduce(0) { partial, bond in
                partial + bondOrderValue(bond.order)
            }
            let capacity = max(0, preferredValence(for: atom) - (bondOrderSum + currentH))

            let base: Int
            switch element {
            case "O": base = 108
            case "N": base = 96
            case "S": base = 88
            case "P": base = 82
            case "C": base = 52
            default: base = 36
            }
            let chargeBonus = atom.charge < 0 ? 24 : (atom.charge > 0 ? -10 : 0)
            return base + chargeBonus + capacity * 16 - currentH * 6
        }

        func deprotonationScore(atomID: Int) -> Int {
            guard let atom = molecule.atom(id: atomID) else { return Int.min }
            let currentH = hydrogenByAtom[atomID] ?? 0
            guard currentH > 0 else { return Int.min }

            let element = atom.element.uppercased()
            let base: Int
            switch element {
            case "O": base = 112
            case "S": base = 96
            case "N": base = 84
            case "C": base = 48
            default: base = 30
            }
            let chargeBonus = atom.charge > 0 ? 20 : 0
            return base + chargeBonus + currentH * 8
        }

        let atomIDs = molecule.atoms.map(\.id)
        if protonDelta > 0 {
            for _ in 0..<protonDelta {
                guard let atomID = atomIDs.max(by: { protonationScore(atomID: $0) < protonationScore(atomID: $1) }),
                    let atomIndex = atomIndexByID[atomID]
                else { break }
                hydrogenByAtom[atomID, default: 0] += 1
                molecule.atoms[atomIndex].charge += 1
            }
        } else {
            for _ in 0..<(-protonDelta) {
                guard let atomID = atomIDs.max(by: { deprotonationScore(atomID: $0) < deprotonationScore(atomID: $1) }),
                    let atomIndex = atomIndexByID[atomID],
                    (hydrogenByAtom[atomID] ?? 0) > 0
                else { break }
                hydrogenByAtom[atomID, default: 0] = max(0, (hydrogenByAtom[atomID] ?? 0) - 1)
                molecule.atoms[atomIndex].charge -= 1
            }
        }
    }

    private static func applyChargeDistribution(_ componentCharges: [Int], to molecule: inout Molecule) {
        guard !componentCharges.isEmpty else { return }
        guard !molecule.atoms.isEmpty else { return }

        let components = connectedComponents(in: molecule)
        if componentCharges.count == components.count {
            for (idx, component) in components.enumerated() {
                distributeCharge(componentCharges[idx], in: component, molecule: &molecule)
            }
            return
        }

        let total = componentCharges.reduce(0, +)
        let allAtoms = Set(molecule.atoms.map(\.id))
        distributeCharge(total, in: allAtoms, molecule: &molecule)
    }

    private static func connectedComponents(in molecule: Molecule) -> [Set<Int>] {
        let ids = molecule.atoms.map(\.id).sorted()
        var seen: Set<Int> = []
        var components: [Set<Int>] = []

        for seed in ids where !seen.contains(seed) {
            var stack: [Int] = [seed]
            var comp: Set<Int> = [seed]
            seen.insert(seed)

            while let current = stack.popLast() {
                for nxt in molecule.neighbors(of: current) where !seen.contains(nxt) {
                    seen.insert(nxt)
                    comp.insert(nxt)
                    stack.append(nxt)
                }
            }

            components.append(comp)
        }

        return components.sorted { (lhs, rhs) in
            (lhs.min() ?? 0) < (rhs.min() ?? 0)
        }
    }

    private static func distributeCharge(
        _ totalCharge: Int,
        in component: Set<Int>,
        molecule: inout Molecule
    ) {
        guard totalCharge != 0 else { return }
        guard !component.isEmpty else { return }

        var atomIndexByID: [Int: Int] = [:]
        for idx in molecule.atoms.indices {
            atomIndexByID[molecule.atoms[idx].id] = idx
        }

        let degreeByAtom = Dictionary(uniqueKeysWithValues: component.map { ($0, molecule.neighbors(of: $0).count) })

        func chooseCandidate(positive: Bool) -> Int? {
            let candidates = component.compactMap { atomID -> (Int, Int)? in
                guard let idx = atomIndexByID[atomID] else { return nil }
                let atom = molecule.atoms[idx]
                let degree = degreeByAtom[atomID] ?? 0
                let score = chargePlacementScore(atom: atom, degree: degree, positive: positive)
                return (atomID, score)
            }
            return candidates.max { lhs, rhs in
                if lhs.1 != rhs.1 { return lhs.1 < rhs.1 }
                return lhs.0 > rhs.0
            }?.0
        }

        if totalCharge > 0 {
            for _ in 0..<totalCharge {
                guard let atomID = chooseCandidate(positive: true),
                    let idx = atomIndexByID[atomID]
                else { break }
                molecule.atoms[idx].charge += 1
            }
        } else {
            for _ in 0..<(-totalCharge) {
                guard let atomID = chooseCandidate(positive: false),
                    let idx = atomIndexByID[atomID]
                else { break }
                molecule.atoms[idx].charge -= 1
            }
        }
    }

    private static func chargePlacementScore(atom: Atom, degree: Int, positive: Bool) -> Int {
        let element = atom.element.uppercased()
        let terminalBonus = degree <= 1 ? 8 : 0
        let chargePenalty = abs(atom.charge) * 28

        let base: Int
        if positive {
            switch element {
            case "N": base = 96
            case "P": base = 92
            case "S": base = 84
            case "O": base = 72
            case "B": base = 60
            case "C": base = 46
            case "F", "CL", "BR", "I": base = 30
            default: base = 24
            }
            let neutralizeBonus = atom.charge < 0 ? 18 : 0
            return base + terminalBonus + neutralizeBonus - chargePenalty
        }

        switch element {
        case "O": base = 100
        case "S": base = 88
        case "N": base = 78
        case "F", "CL", "BR", "I": base = 72
        case "B": base = 58
        case "C": base = 44
        case "P": base = 36
        default: base = 20
        }
        let neutralizeBonus = atom.charge > 0 ? 18 : 0
        return base + terminalBonus + neutralizeBonus - chargePenalty
    }

    private static func distributeMobileHydrogens(
        _ groups: [InChIMobileHydrogenGroup],
        in molecule: Molecule,
        hydrogenByAtom: inout [Int: Int]
    ) {
        guard !groups.isEmpty else { return }

        for group in groups {
            let candidates = group.candidateAtoms.sorted()
            guard !candidates.isEmpty else { continue }

            for _ in 0..<group.count {
                let chosen = candidates.max { lhs, rhs in
                    let l = mobileHydrogenScore(atomID: lhs, molecule: molecule, hydrogenByAtom: hydrogenByAtom)
                    let r = mobileHydrogenScore(atomID: rhs, molecule: molecule, hydrogenByAtom: hydrogenByAtom)
                    if l != r { return l < r }
                    return lhs > rhs
                }
                guard let atomID = chosen else { continue }
                hydrogenByAtom[atomID, default: 0] += 1
            }
        }
    }

    private static func mobileHydrogenScore(
        atomID: Int,
        molecule: Molecule,
        hydrogenByAtom: [Int: Int]
    ) -> Int {
        guard let atom = molecule.atom(id: atomID) else { return Int.min }

        let element = atom.element.uppercased()
        let currentHydrogenCount = hydrogenByAtom[atomID] ?? 0
        let bondOrderSum = molecule.bonds(forAtom: atomID)
            .reduce(0) { partial, bond in
                partial + bondOrderValue(bond.order)
            }

        let target = preferredValence(for: atom)
        let need = max(0, target - (bondOrderSum + currentHydrogenCount))

        let elementScore: Int = {
            switch element {
            case "O": return 96
            case "N": return 90
            case "S": return 82
            case "P": return 70
            case "C": return 44
            default: return 32
            }
        }()

        let chargeBonus = atom.charge < 0 ? 20 : (atom.charge > 0 ? -20 : 0)
        return elementScore + need * 18 + chargeBonus - currentHydrogenCount * 6
    }

    private static func applyTetrahedralLayer(layers: [Character: String], to molecule: inout Molecule) {
        guard let tLayer = layers["t"], !tLayer.isEmpty else { return }

        var chiralityByAtom: [Int: AtomChirality] = [:]
        for token in splitTopLevel(tLayer, separators: [",", ";"]) {
            let piece = token.trimmingCharacters(in: .whitespaces)
            guard !piece.isEmpty else { continue }

            let atomDigits = piece.prefix { $0.isNumber }
            guard !atomDigits.isEmpty, let atomID = boundedInt(atomDigits) else { continue }

            let suffix = piece.dropFirst(atomDigits.count)
            if suffix.contains("+") {
                chiralityByAtom[atomID] = .clockwise
            } else if suffix.contains("-") {
                chiralityByAtom[atomID] = .anticlockwise
            }
        }

        let shouldInvert = shouldInvertTetrahedralParity(mLayer: layers["m"])
        for i in molecule.atoms.indices {
            let id = molecule.atoms[i].id
            guard var chirality = chiralityByAtom[id] else { continue }

            if shouldInvert {
                switch chirality {
                case .clockwise:
                    chirality = .anticlockwise
                case .anticlockwise:
                    chirality = .clockwise
                case .none:
                    break
                }
            }

            molecule.atoms[i].chirality = chirality
        }
    }

    private static func shouldInvertTetrahedralParity(mLayer: String?) -> Bool {
        guard let mLayer, !mLayer.isEmpty else { return false }
        let firstToken = splitTopLevel(mLayer, separators: [",", ";"]).first ?? mLayer
        let value = firstToken.trimmingCharacters(in: .whitespaces)
        return value == "0"
    }

    private static func assignInferredBondOrders(to molecule: inout Molecule, hydrogenByAtom: [Int: Int]) {
        guard !molecule.bonds.isEmpty else { return }

        let degreeByAtom = atomDegrees(in: molecule)
        let ringEdges = ringEdges(in: molecule)

        var deficits = valenceDeficits(in: molecule, hydrogenByAtom: hydrogenByAtom)

        while let idx = bestTripleCandidate(
            in: molecule,
            deficits: deficits,
            degreeByAtom: degreeByAtom,
            ringEdges: ringEdges)
        {
            let a = molecule.bonds[idx].a1
            let b = molecule.bonds[idx].a2
            molecule.bonds[idx].order = .triple
            deficits[a, default: 0] = max(0, deficits[a, default: 0] - 2)
            deficits[b, default: 0] = max(0, deficits[b, default: 0] - 2)
        }

        while let idx = bestDoubleCandidate(
            in: molecule,
            deficits: deficits,
            degreeByAtom: degreeByAtom,
            ringEdges: ringEdges)
        {
            let a = molecule.bonds[idx].a1
            let b = molecule.bonds[idx].a2
            molecule.bonds[idx].order = .double
            deficits[a, default: 0] = max(0, deficits[a, default: 0] - 1)
            deficits[b, default: 0] = max(0, deficits[b, default: 0] - 1)
        }
    }

    private static func atomDegrees(in molecule: Molecule) -> [Int: Int] {
        var degree: [Int: Int] = [:]
        for bond in molecule.bonds {
            degree[bond.a1, default: 0] += 1
            degree[bond.a2, default: 0] += 1
        }
        return degree
    }

    private static func ringEdges(in molecule: Molecule) -> Set<InChIEdgeKey> {
        let rings = molecule.simpleCycles(maxSize: 12)
        var edges: Set<InChIEdgeKey> = []
        for ring in rings where ring.count >= 3 {
            for i in 0..<ring.count {
                edges.insert(InChIEdgeKey(ring[i], ring[(i + 1) % ring.count]))
            }
        }
        return edges
    }

    private static func valenceDeficits(in molecule: Molecule, hydrogenByAtom: [Int: Int]) -> [Int: Int] {
        var out: [Int: Int] = [:]
        for atom in molecule.atoms {
            var target = preferredValence(for: atom)
            if atom.element.uppercased() == "S", atom.charge == 0 {
                // InChI connectivity omits bond orders. Terminal oxygen without its
                // assigned hydrogen needs an oxo bond; sulfur can use valence 4 or 6.
                // Keep divalent sulfur for sulfides and aromatic sulfur. Hydrogenated
                // and anionic oxygens do not create an extra bond-order demand.
                let sulfurBonds = molecule.bonds(forAtom: atom.id)
                let used =
                    sulfurBonds.reduce(0) { $0 + bondOrderValue($1.order) }
                    + (hydrogenByAtom[atom.id] ?? 0)
                let oxoDemand = sulfurBonds.reduce(0) { demand, bond in
                    let otherID = bond.a1 == atom.id ? bond.a2 : bond.a1
                    guard let other = molecule.atom(id: otherID), other.element.uppercased() == "O",
                        molecule.bonds(forAtom: otherID).count == 1
                    else { return demand }
                    return demand
                        + max(
                            0,
                            preferredValence(for: other)
                                - bondOrderValue(bond.order) - (hydrogenByAtom[otherID] ?? 0))
                }
                target = [2, 4, 6].first { $0 >= used + oxoDemand } ?? target
            }
            guard target > 0 else {
                out[atom.id] = 0
                continue
            }

            let usedFromBonds = molecule.bonds(forAtom: atom.id).reduce(0) { partial, bond in
                partial + bondOrderValue(bond.order)
            }
            let used = usedFromBonds + (hydrogenByAtom[atom.id] ?? 0)
            out[atom.id] = max(0, target - used)
        }
        return out
    }

    private static func preferredValence(for atom: Atom) -> Int {
        switch atom.element.uppercased() {
        case "C":
            return atom.charge == 0 ? 4 : 3
        case "N":
            return atom.charge > 0 ? 4 : (atom.charge < 0 ? 2 : 3)
        case "O":
            return atom.charge > 0 ? 3 : (atom.charge < 0 ? 1 : 2)
        case "S":
            return atom.charge > 0 ? 3 : (atom.charge < 0 ? 1 : 2)
        case "P":
            return atom.charge > 0 ? 4 : 3
        case "B":
            return atom.charge < 0 ? 4 : 3
        case "F", "CL", "BR", "I":
            return 1
        default:
            return 0
        }
    }

    private static func bondOrderValue(_ order: BondOrder) -> Int {
        switch order {
        case .single:
            return 1
        case .double:
            return 2
        case .triple:
            return 3
        case .aromatic:
            return 2
        }
    }

    private static func bestTripleCandidate(
        in molecule: Molecule,
        deficits: [Int: Int],
        degreeByAtom: [Int: Int],
        ringEdges: Set<InChIEdgeKey>
    ) -> Int? {
        let elementByAtom = Dictionary(uniqueKeysWithValues: molecule.atoms.map { ($0.id, $0.element.uppercased()) })

        var best: (idx: Int, score: Int)?
        for idx in molecule.bonds.indices {
            let bond = molecule.bonds[idx]
            guard bond.order == .single else { continue }

            let a = bond.a1
            let b = bond.a2
            guard deficits[a, default: 0] >= 2, deficits[b, default: 0] >= 2 else { continue }

            let degA = degreeByAtom[a, default: 0]
            let degB = degreeByAtom[b, default: 0]
            let eA = elementByAtom[a] ?? ""
            let eB = elementByAtom[b] ?? ""

            var score = 0
            if ringEdges.contains(InChIEdgeKey(a, b)) {
                score -= 8
            }
            if degA == 1 || degB == 1 {
                score += 8
            }
            if (eA == "C" && eB == "N") || (eA == "N" && eB == "C") {
                score += 4
            }
            if eA == "C" && eB == "C" {
                score += 2
            }

            if score <= 0 { continue }
            if best == nil || score > best!.score {
                best = (idx, score)
            }
        }

        return best?.idx
    }

    private static func bestDoubleCandidate(
        in molecule: Molecule,
        deficits: [Int: Int],
        degreeByAtom: [Int: Int],
        ringEdges: Set<InChIEdgeKey>
    ) -> Int? {
        let elementByAtom = Dictionary(uniqueKeysWithValues: molecule.atoms.map { ($0.id, $0.element.uppercased()) })

        var best: (idx: Int, score: Int)?
        for idx in molecule.bonds.indices {
            let bond = molecule.bonds[idx]
            guard bond.order == .single else { continue }

            let a = bond.a1
            let b = bond.a2
            guard deficits[a, default: 0] >= 1, deficits[b, default: 0] >= 1 else { continue }

            let key = InChIEdgeKey(a, b)
            let degA = degreeByAtom[a, default: 0]
            let degB = degreeByAtom[b, default: 0]
            let eA = elementByAtom[a] ?? ""
            let eB = elementByAtom[b] ?? ""

            var score = 0
            if ringEdges.contains(key) {
                score += 7
            }

            if (eA == "C" && (eB == "O" || eB == "S" || eB == "N") && degB == 1)
                || (eB == "C" && (eA == "O" || eA == "S" || eA == "N") && degA == 1)
            {
                score += 10
            }

            if eA == "C" && eB == "C" && degA == 2 && degB == 2 {
                score += 5
            }

            if degA == 1 && degB == 1 {
                score -= 10
            }

            if (eA == "O" && degA > 1) || (eB == "O" && degB > 1) {
                score -= 3
            }

            score += min(2, deficits[a, default: 0]) + min(2, deficits[b, default: 0])
            if score <= 0 { continue }

            if best == nil || score > best!.score {
                best = (idx, score)
            }
        }

        return best?.idx
    }

    private static func splitTopLevel(_ text: String, separators: Set<Character>) -> [String] {
        var out: [String] = []
        var level = 0
        var chunk = ""

        for ch in text {
            if ch == "(" {
                level += 1
                chunk.append(ch)
                continue
            }
            if ch == ")" {
                level = max(0, level - 1)
                chunk.append(ch)
                continue
            }
            if level == 0 && separators.contains(ch) {
                out.append(chunk)
                chunk = ""
                continue
            }
            chunk.append(ch)
        }

        if !chunk.isEmpty {
            out.append(chunk)
        }
        return out
    }

    private static func parseAtomSpec(_ atomSpec: String, atomCount: Int) -> [Int] {
        var clean = atomSpec.trimmingCharacters(in: .whitespaces)
        while clean.hasPrefix("("), clean.hasSuffix(")"), clean.count >= 2 {
            clean.removeFirst()
            clean.removeLast()
            clean = clean.trimmingCharacters(in: .whitespaces)
        }
        guard !clean.isEmpty else { return [] }

        var out: [Int] = []
        for part in clean.split(separator: ",") {
            var token = part.trimmingCharacters(in: .whitespaces)
            if token.hasSuffix("?") || token.hasSuffix("+") || token.hasSuffix("-") {
                token = String(token.dropLast())
            }
            token = token.trimmingCharacters(in: .whitespaces)
            guard !token.isEmpty else { continue }

            if let dash = token.firstIndex(of: "-") {
                let left = token[..<dash]
                let right = token[token.index(after: dash)...]
                if let start = boundedInt(left), let end = boundedInt(right) {
                    // Clamp to the atom range before iterating: an untrusted range can be huge.
                    let low = max(1, min(start, end))
                    let high = min(atomCount, max(start, end))
                    if low <= high {
                        out.append(contentsOf: low...high)
                    }
                    continue
                }
            }

            if let id = boundedInt(token), id >= 1, id <= atomCount {
                out.append(id)
            }
        }

        return Array(Set(out)).sorted()
    }

    private static func parseLeadingInt(_ token: String) -> Int? {
        let digits = token.prefix { $0.isASCII && $0.isNumber }
        guard !digits.isEmpty else { return nil }
        return boundedInt(digits)
    }

    private static func parseSignedInteger(_ token: String) -> Int? {
        let clean = token.trimmingCharacters(in: .whitespacesAndNewlines)
        guard !clean.isEmpty else { return nil }

        if let value = boundedInt(clean) {
            return value
        }

        guard let first = clean.first, (first == "+" || first == "-") else { return nil }
        let magnitudeToken = String(clean.dropFirst())
        guard let magnitude = boundedInt(magnitudeToken) else { return nil }
        return first == "-" ? -magnitude : magnitude
    }

    private static func parseInteger(_ text: String, from index: inout String.Index) -> Int {
        var number = 0
        var idx = index
        while idx < text.endIndex, text[idx].isASCII, let digit = text[idx].wholeNumberValue {
            // Saturate instead of overflowing; no valid atom number comes close.
            number = min(maximumParsedInteger + 1, number * 10 + digit)
            idx = text.index(after: idx)
        }
        index = idx
        return number
    }

    /// Integers in a valid InChI are atom numbers, counts, charges and mass shifts,
    /// all far below this bound. Larger values in untrusted text are rejected so
    /// later arithmetic and loops stay bounded.
    private static let maximumParsedInteger = 10_000_000

    private static func boundedInt<S: StringProtocol>(_ text: S) -> Int? {
        guard let value = Int(text), abs(value) <= maximumParsedInteger else { return nil }
        return value
    }
}
