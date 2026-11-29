import Foundation

/// Swift counterpart of CDK's `org.openscience.cdk.smiles.SmilesParser`.
public final class CDKSmilesParser {
    public let flavor: CDKSmiFlavor
    /// Disable layout for chemistry-only workloads. Explicit CX coordinates are still preserved.
    public let generateCoordinates: Bool

    public init(flavor: CDKSmiFlavor = .cdkDefault, generateCoordinates: Bool = true) {
        self.flavor = flavor
        self.generateCoordinates = generateCoordinates
    }

    public func parseSmiles(_ smiles: String) throws -> Molecule {
        let cxEnabled = flavor.contains(.cxsmiles) || !flavor.intersection(.cxAll).isEmpty
        let split = try CDKCxSmilesParser.split(smiles, enabled: cxEnabled)
        var molecule = try parseCoreSmiles(split.coreSmiles)
        try CDKCxSmilesParser.apply(to: &molecule, state: split.state) { [self] definition in
            try parseSmiles(definition)
        }
        let needsGeneratedLayout =
            split.state.atomCoordinates.isEmpty
            && (!split.state.rGroupDefinitions.isEmpty || !split.state.linkNodes.isEmpty
                || !split.state.sgroups.isEmpty || !split.state.positionalVariations.isEmpty)
        if generateCoordinates && needsGeneratedLayout {
            molecule = Depiction2DGenerator.generate(for: molecule)
            molecule.assignWedgeHashFromChiralCenters()
        }
        if let title = split.title {
            molecule.name = title
        }
        return molecule
    }

    public func parseCoreSmiles(_ smiles: String) throws -> Molecule {
        try parseCoreSmiles(smiles, preview: nil)
    }

    func parseCoreSmiles(_ smiles: String, preview: CDKSmilesPreviewContext?) throws -> Molecule {
        let source = smiles.trimmingCharacters(in: .whitespacesAndNewlines)
        guard !source.isEmpty else { throw ChemError.emptyInput }

        struct BracketAtomDescriptor {
            var element: String
            var aromatic: Bool
            var charge: Int
            var isotopeMass: Int?
            var chirality: AtomChirality
            var explicitHydrogenCount: Int
            var hasExplicitHydrogenSpecification: Bool
            var exactDegree: Int?
            var totalConnectivity: Int?
            var valence: Int?
            var ringMembership: Int?
            var ringSize: Int?
            var unsaturated: Int?
            var atomClass: Int?
            var atomMapNumber: Int?
        }

        struct RingClosureState {
            let atomID: Int
            let explicitOrder: BondOrder?
            let directionalStereo: BondStereo?
        }

        var molecule = Molecule(name: "SMILES")
        var nextAtomID = 0
        var nextBondID = 0

        var currentAtom: Int? = nil
        var branchStack: [(parent: Int, atomCount: Int)] = []
        var ringClosures: [Int: RingClosureState] = [:]

        var pendingOrder: BondOrder? = nil
        var pendingDirectionalStereo: BondStereo? = nil

        var i = source.startIndex

        func peek(_ offset: Int = 0) -> Character? {
            var cursor = i
            for _ in 0..<offset {
                guard cursor < source.endIndex else { return nil }
                cursor = source.index(after: cursor)
            }
            return cursor < source.endIndex ? source[cursor] : nil
        }

        func advance() {
            i = source.index(after: i)
        }

        func readDigits(maxCount: Int? = nil) -> String {
            var digits = ""
            while let ch = peek(), ch.isNumber {
                if let maxCount, digits.count >= maxCount { break }
                digits.append(ch)
                advance()
            }
            return digits
        }

        func normalizeElement(
            symbol: String,
            aromatic: Bool,
            isotopeMass: Int?
        ) -> (symbol: String, aromatic: Bool, isotopeMass: Int?) {
            switch symbol.uppercased() {
            case "D":
                return ("H", aromatic, isotopeMass ?? 2)
            case "T":
                return ("H", aromatic, isotopeMass ?? 3)
            default:
                let normalized = symbol.prefix(1).uppercased() + symbol.dropFirst().lowercased()
                return (normalized, aromatic, isotopeMass)
            }
        }

        var stereoNeighborOrder: [Int: [Int]] = [:]
        var followsPrecedingAtom: Set<Int> = []

        func appendAtom(
            element: String,
            aromatic: Bool = false,
            charge: Int = 0,
            isotopeMass: Int? = nil,
            chirality: AtomChirality = .none,
            explicitHydrogenCount: Int? = nil,
            exactDegree: Int? = nil,
            totalConnectivity: Int? = nil,
            valence: Int? = nil,
            ringMembership: Int? = nil,
            ringSize: Int? = nil,
            unsaturated: Int? = nil,
            atomClass: Int? = nil,
            atomMapNumber: Int? = nil
        ) -> Int {
            nextAtomID += 1
            let atom = Self.makeAtom(
                id: nextAtomID, element: element, aromatic: aromatic, charge: charge,
                isotopeMass: isotopeMass, chirality: chirality, explicitHydrogenCount: explicitHydrogenCount,
                substitutionCount: exactDegree ?? totalConnectivity, unsaturated: unsaturated ?? valence,
                ringBondCount: ringMembership ?? ringSize, atomClass: atomClass, atomMapNumber: atomMapNumber)
            stereoNeighborOrder[atom.id] = currentAtom.map { [$0] } ?? []
            if currentAtom != nil { followsPrecedingAtom.insert(atom.id) }
            if chirality != .none, explicitHydrogenCount == 1 {
                stereoNeighborOrder[atom.id, default: []].append(atom.id)
            }
            molecule.atoms.append(atom)
            return atom.id
        }

        func appendBond(_ a1: Int, _ a2: Int, order: BondOrder, stereo: BondStereo = .none) {
            for (center, neighbor) in [(a1, a2), (a2, a1)] {
                if !stereoNeighborOrder[center, default: []].contains(neighbor) {
                    stereoNeighborOrder[center, default: []].append(neighbor)
                }
            }
            nextBondID += 1
            molecule.bonds.append(Bond(id: nextBondID, a1: a1, a2: a2, order: order, stereo: stereo))
        }

        func atomIsAromatic(_ atomID: Int) -> Bool {
            molecule.atom(id: atomID)?.aromatic == true
        }

        func resolveBondOrder(a1: Int, a2: Int, explicit: BondOrder?) -> BondOrder {
            if let explicit { return explicit }
            if flavor.contains(.useAromaticSymbols) && atomIsAromatic(a1) && atomIsAromatic(a2) {
                return .aromatic
            }
            return .single
        }

        func parseRingIndex() throws -> Int? {
            guard let ch = peek() else { return nil }
            if ch.isNumber {
                advance()
                return Int(String(ch))
            }
            if ch == "%" {
                advance()
                let digits = readDigits(maxCount: 2)
                guard digits.count == 2, let idx = Int(digits) else {
                    if preview != nil, i == source.endIndex {
                        throw CDKSmilesPreviewInterruption.incomplete(.ringIndex)
                    }
                    throw ChemError.parseFailed("Invalid ring index after '%' in SMILES.")
                }
                return idx
            }
            return nil
        }

        func parsePlainAtom() -> (element: String, aromatic: Bool, isotopeMass: Int?)? {
            guard let c0 = peek() else { return nil }
            if c0 == "*" {
                advance()
                return ("*", false, nil)
            }

            if c0.isLowercase {
                if let c1 = peek(1) {
                    let pair = "\(c0)\(c1)"
                    if pair == "se" || pair == "as" {
                        advance()
                        advance()
                        let normalized = normalizeElement(symbol: pair, aromatic: true, isotopeMass: nil)
                        return (normalized.symbol, normalized.aromatic, normalized.isotopeMass)
                    }
                }
                if ["b", "c", "n", "o", "p", "s"].contains(c0) {
                    advance()
                    let normalized = normalizeElement(symbol: String(c0), aromatic: true, isotopeMass: nil)
                    return (normalized.symbol, normalized.aromatic, normalized.isotopeMass)
                }
                return nil
            }

            guard c0.isUppercase else { return nil }
            if let c1 = peek(1) {
                let pair = "\(c0)\(c1)"
                if pair == "Cl" || pair == "Br" {
                    advance()
                    advance()
                    let normalized = normalizeElement(symbol: pair, aromatic: false, isotopeMass: nil)
                    return (normalized.symbol, normalized.aromatic, normalized.isotopeMass)
                }
            }

            advance()
            let normalized = normalizeElement(symbol: String(c0), aromatic: false, isotopeMass: nil)
            return (normalized.symbol, normalized.aromatic, normalized.isotopeMass)
        }

        func parseCharge() -> Int {
            guard let signChar = peek(), signChar == "+" || signChar == "-" else { return 0 }
            let sign = (signChar == "+") ? 1 : -1
            advance()

            if let first = peek(), first.isNumber {
                let digits = readDigits()
                return sign * (Int(digits) ?? 1)
            }

            var magnitude = 1
            while let repeated = peek(), repeated == signChar {
                magnitude += 1
                advance()
            }
            return sign * magnitude
        }

        func parseBracketAtom() throws -> BracketAtomDescriptor {
            guard peek() == "[" else {
                throw ChemError.parseFailed("Invalid bracket atom start.")
            }
            advance()  // '['

            let isotopeDigits = readDigits()
            let isotopeMass = isotopeDigits.isEmpty ? nil : Int(isotopeDigits)

            guard let head = peek() else {
                if preview != nil { throw CDKSmilesPreviewInterruption.incomplete(.atom) }
                throw ChemError.parseFailed("Unterminated bracket atom.")
            }

            let rawSymbol: String
            let aromatic: Bool

            if head == "*" {
                rawSymbol = "*"
                aromatic = false
                advance()
            } else if head.isUppercase {
                var symbol = String(head)
                advance()
                if let tail = peek(), tail.isLowercase {
                    symbol.append(tail)
                    advance()
                }
                rawSymbol = symbol
                aromatic = false
            } else if head.isLowercase {
                if let c1 = peek(1), "\(head)\(c1)" == "se" || "\(head)\(c1)" == "as" {
                    rawSymbol = "\(head)\(c1)"
                    advance()
                    advance()
                } else {
                    rawSymbol = String(head)
                    advance()
                }
                aromatic = true
            } else {
                throw ChemError.parseFailed("Invalid bracket atom element token.")
            }

            let normalized = normalizeElement(
                symbol: rawSymbol, aromatic: aromatic, isotopeMass: isotopeMass)
            if preview != nil, normalized.symbol != "*", CDKIsotopes.atomicNumber(symbol: normalized.symbol) == nil {
                throw ChemError.parseFailed("Unknown element symbol.")
            }
            var descriptor = BracketAtomDescriptor(
                element: normalized.symbol,
                aromatic: normalized.aromatic,
                charge: 0,
                isotopeMass: normalized.isotopeMass,
                chirality: .none,
                explicitHydrogenCount: 0,
                hasExplicitHydrogenSpecification: false,
                exactDegree: nil,
                totalConnectivity: nil,
                valence: nil,
                ringMembership: nil,
                ringSize: nil,
                unsaturated: nil,
                atomClass: nil,
                atomMapNumber: nil)

            while let ch = peek(), ch != "]" {
                if ch == "@" {
                    advance()
                    var atCount = 1
                    while peek() == "@" {
                        atCount += 1
                        advance()
                    }
                    descriptor.chirality = atCount >= 2 ? .anticlockwise : .clockwise

                    // Consume optional chiral class suffix (TH1, AL2, SP1, TBx, OHx).
                    let classStart = i
                    var classToken = ""
                    while let letter = peek(), letter.isLetter {
                        classToken.append(letter)
                        advance()
                    }
                    let rankToken = readDigits()
                    let known = ["TH", "AL", "SP", "TB", "OH"]
                    if !classToken.isEmpty && !known.contains(classToken.uppercased()) {
                        i = classStart
                    } else {
                        if !classToken.isEmpty {
                            if preview != nil, i == source.endIndex, rankToken.isEmpty,
                                "TH".hasPrefix(classToken)
                            {
                                throw CDKSmilesPreviewInterruption.incomplete(.atom)
                            }
                            guard classToken == "TH", atCount == 1, let rank = Int(rankToken), rank == 1 || rank == 2
                            else {
                                throw ChemError.parseFailed(
                                    "Unsupported atom stereo class; use CDKQueryStructure for SP, TB and OH query stereo."
                                )
                            }
                            descriptor.chirality = rank == 1 ? .clockwise : .anticlockwise
                        }
                    }
                    continue
                }

                if ch == "D" {
                    advance()
                    let digits = readDigits()
                    descriptor.exactDegree = digits.isEmpty ? 1 : Int(digits)
                    continue
                }

                if ch == "X" {
                    advance()
                    let digits = readDigits()
                    descriptor.totalConnectivity = digits.isEmpty ? 1 : Int(digits)
                    continue
                }

                if ch == "v" {
                    advance()
                    let digits = readDigits()
                    descriptor.valence = digits.isEmpty ? 0 : Int(digits)
                    continue
                }

                if ch == "R" {
                    advance()
                    let digits = readDigits()
                    descriptor.ringMembership = digits.isEmpty ? 1 : Int(digits)
                    continue
                }

                if ch == "r" {
                    advance()
                    let digits = readDigits()
                    descriptor.ringSize = digits.isEmpty ? 0 : Int(digits)
                    continue
                }

                if ch == "u" {
                    advance()
                    let digits = readDigits()
                    descriptor.unsaturated = digits.isEmpty ? 1 : Int(digits)
                    continue
                }

                if ch == "H" {
                    advance()
                    let countDigits = readDigits()
                    let hCount = countDigits.isEmpty ? 1 : (Int(countDigits) ?? 1)
                    descriptor.hasExplicitHydrogenSpecification = true
                    descriptor.explicitHydrogenCount += max(0, hCount)
                    continue
                }

                if ch == "+" || ch == "-" {
                    descriptor.charge += parseCharge()
                    continue
                }

                if ch == ":" {
                    advance()
                    let digits = readDigits()
                    if let value = Int(digits), !digits.isEmpty {
                        descriptor.atomClass = value
                        descriptor.atomMapNumber = value
                    } else if flavor.contains(.strict) {
                        if preview != nil, i == source.endIndex {
                            throw CDKSmilesPreviewInterruption.incomplete(.atom)
                        }
                        throw ChemError.parseFailed("Missing atom-class/map index after ':' in bracket atom.")
                    }
                    continue
                }

                if ch == ";" || ch == "&" || ch == "," {
                    advance()
                    continue
                }

                if flavor.contains(.strict) {
                    throw ChemError.parseFailed(
                        "Unsupported bracket decorator '\(ch)' in strict SMILES mode.")
                }
                advance()
            }

            guard peek() == "]" else {
                if preview != nil { throw CDKSmilesPreviewInterruption.incomplete(.atom) }
                throw ChemError.parseFailed("Unterminated bracket atom.")
            }
            advance()  // ']'
            return descriptor
        }

        func connectCurrentTo(_ newAtomID: Int) {
            guard let cur = currentAtom else {
                currentAtom = newAtomID
                pendingOrder = nil
                pendingDirectionalStereo = nil
                return
            }

            let order = resolveBondOrder(a1: cur, a2: newAtomID, explicit: pendingOrder)
            let stereo = (order == .single) ? (pendingDirectionalStereo ?? .none) : .none
            appendBond(cur, newAtomID, order: order, stereo: stereo)

            currentAtom = newAtomID
            pendingOrder = nil
            pendingDirectionalStereo = nil
        }

        while i < source.endIndex {
            if let preview { try preview.check(atomCount: molecule.atoms.count) }
            guard let ch = peek() else { break }
            do {
                switch ch {
                case "(":
                    guard let cur = currentAtom, pendingOrder == nil,
                        branchStack.last?.atomCount != molecule.atoms.count
                    else {
                        throw ChemError.parseFailed("Branch start '(' has no parent atom.")
                    }
                    branchStack.append((cur, molecule.atoms.count))
                    advance()

                case ")":
                    guard let parent = branchStack.popLast() else {
                        throw ChemError.parseFailed("Branch close ')' without matching '('.")
                    }
                    guard molecule.atoms.count > parent.atomCount, currentAtom != nil, pendingOrder == nil else {
                        throw ChemError.parseFailed("Empty or incomplete branch in SMILES.")
                    }
                    currentAtom = parent.parent
                    advance()

                case "-", "=", "#", ":", "/", "\\":
                    guard currentAtom != nil, pendingOrder == nil else {
                        throw ChemError.parseFailed("Bond token has no preceding atom or follows another bond token.")
                    }
                    switch ch {
                    case "-":
                        pendingOrder = .single
                        pendingDirectionalStereo = nil
                    case "=":
                        pendingOrder = .double
                        pendingDirectionalStereo = nil
                    case "#":
                        pendingOrder = .triple
                        pendingDirectionalStereo = nil
                    case ":":
                        pendingOrder = .aromatic
                        pendingDirectionalStereo = nil
                    case "/":
                        pendingOrder = pendingOrder ?? .single
                        pendingDirectionalStereo = .up
                    case "\\":
                        pendingOrder = pendingOrder ?? .single
                        pendingDirectionalStereo = .down
                    default:
                        break
                    }
                    advance()

                case ".":
                    guard currentAtom != nil, pendingOrder == nil,
                        branchStack.last?.atomCount != molecule.atoms.count
                    else { throw ChemError.parseFailed("Invalid disconnected-fragment separator.") }
                    currentAtom = nil
                    pendingOrder = nil
                    pendingDirectionalStereo = nil
                    advance()

                case "0"..."9", "%":
                    guard branchStack.last?.atomCount != molecule.atoms.count else {
                        throw ChemError.parseFailed("A branch must start with an atom.")
                    }
                    guard let ringIndex = try parseRingIndex() else {
                        throw ChemError.parseFailed("Invalid ring closure token in SMILES.")
                    }
                    guard let cur = currentAtom else {
                        throw ChemError.parseFailed("Ring closure '\(ringIndex)' has no current atom.")
                    }

                    if let open = ringClosures[ringIndex] {
                        guard open.atomID != cur,
                            !molecule.bonds.contains(where: {
                                ($0.a1 == open.atomID && $0.a2 == cur) || ($0.a2 == open.atomID && $0.a1 == cur)
                            })
                        else { throw ChemError.parseFailed("Ring closure creates a self or duplicate bond.") }
                        ringClosures[ringIndex] = nil

                        if let left = open.explicitOrder, let right = pendingOrder, left != right {
                            throw ChemError.parseFailed("Conflicting ring bond order for closure \(ringIndex).")
                        }

                        let explicitOrder = pendingOrder ?? open.explicitOrder
                        let order = resolveBondOrder(a1: open.atomID, a2: cur, explicit: explicitOrder)
                        let stereo =
                            (order == .single)
                            ? (pendingDirectionalStereo ?? open.directionalStereo ?? .none) : .none
                        if let slot = stereoNeighborOrder[open.atomID]?.firstIndex(of: -ringIndex - 1) {
                            stereoNeighborOrder[open.atomID]?[slot] = cur
                        }
                        appendBond(open.atomID, cur, order: order, stereo: stereo)
                    } else {
                        stereoNeighborOrder[cur, default: []].append(-ringIndex - 1)
                        ringClosures[ringIndex] = RingClosureState(
                            atomID: cur,
                            explicitOrder: pendingOrder,
                            directionalStereo: pendingDirectionalStereo)
                    }

                    pendingOrder = nil
                    pendingDirectionalStereo = nil

                case "[":
                    let bracket = try parseBracketAtom()
                    let newID = appendAtom(
                        element: bracket.element,
                        aromatic: bracket.aromatic,
                        charge: bracket.charge,
                        isotopeMass: bracket.isotopeMass,
                        chirality: bracket.chirality,
                        explicitHydrogenCount: bracket.hasExplicitHydrogenSpecification
                            ? bracket.explicitHydrogenCount : nil,
                        exactDegree: bracket.exactDegree,
                        totalConnectivity: bracket.totalConnectivity,
                        valence: bracket.valence,
                        ringMembership: bracket.ringMembership,
                        ringSize: bracket.ringSize,
                        unsaturated: bracket.unsaturated,
                        atomClass: bracket.atomClass,
                        atomMapNumber: bracket.atomMapNumber)
                    connectCurrentTo(newID)

                default:
                    if let atom = parsePlainAtom() {
                        let newID = appendAtom(
                            element: atom.element,
                            aromatic: atom.aromatic,
                            isotopeMass: atom.isotopeMass)
                        connectCurrentTo(newID)
                    } else {
                        throw ChemError.parseFailed("Unexpected token '\(ch)' in SMILES.")
                    }
                }
            } catch CDKSmilesPreviewInterruption.incomplete(let issue) {
                preview?.issues.append(issue)
                break
            }
        }

        if let preview {
            try preview.check(atomCount: molecule.atoms.count)
            if !branchStack.isEmpty { preview.issues.append(.branch) }
            if !ringClosures.isEmpty { preview.issues.append(.ringClosure) }
            if pendingOrder != nil || pendingDirectionalStereo != nil { preview.issues.append(.bond) }
            if currentAtom == nil, !molecule.atoms.isEmpty { preview.issues.append(.fragment) }
            if !preview.issues.isEmpty {
                // Partial neighbor lists cannot establish stereochemistry. Never invent it
                // from a drawing generated for unfinished input.
                for index in molecule.atoms.indices {
                    molecule.atoms[index].chirality = .none
                    molecule.atoms[index].ligandOrderingAtomIDs = nil
                }
                for index in molecule.bonds.indices { molecule.bonds[index].stereo = .none }
                return molecule
            }
        }
        guard !molecule.atoms.isEmpty else {
            throw ChemError.parseFailed("No atoms found.")
        }
        guard branchStack.isEmpty else {
            throw ChemError.parseFailed("Unterminated branch in SMILES.")
        }
        guard ringClosures.isEmpty else {
            let missing = ringClosures.keys.sorted().map(String.init).joined(separator: ",")
            throw ChemError.parseFailed("Unterminated ring closure(s): \(missing).")
        }
        if flavor.contains(.strict), pendingOrder != nil || pendingDirectionalStereo != nil {
            throw ChemError.parseFailed("Dangling bond token at end of SMILES.")
        }
        if flavor.contains(.strict), currentAtom == nil {
            throw ChemError.parseFailed("Missing fragment after '.' in SMILES.")
        }

        for index in molecule.atoms.indices where molecule.atoms[index].chirality != .none {
            let id = molecule.atoms[index].id
            var order = stereoNeighborOrder[id] ?? []
            // A lone pair takes the place an implicit hydrogen would (OpenSMILES),
            // as in `C[S@](=O)CC` or `C[P@](F)Cl`.
            if order.count == 3, (molecule.atoms[index].explicitHydrogenCount ?? 0) == 0, !order.contains(id),
                ["N", "P", "S", "AS", "SE", "TE"].contains(molecule.atoms[index].element.uppercased())
            {
                order.insert(id, at: followsPrecedingAtom.contains(id) ? 1 : 0)
            }
            if order.count == 4 { molecule.atoms[index].ligandOrderingAtomIDs = order }
        }
        try validateAromaticConstraints(in: molecule)
        try annotateDirectionalDoubleBonds(in: &molecule)
        if generateCoordinates {
            molecule = Depiction2DGenerator.generate(for: molecule)
            molecule.coordinatesAreGenerated = true
            molecule.assignWedgeHashFromChiralCenters()
        }
        return molecule
    }

    /// Kept outside `parseCoreSmiles`: building an `Atom` inside that function's
    /// nested closures gives a stack frame that AddressSanitizer builds cannot lower.
    private static func makeAtom(
        id: Int, element: String, aromatic: Bool, charge: Int, isotopeMass: Int?,
        chirality: AtomChirality, explicitHydrogenCount: Int?, substitutionCount: Int?,
        unsaturated: Int?, ringBondCount: Int?, atomClass: Int?, atomMapNumber: Int?
    ) -> Atom {
        Atom(
            id: id, element: element, position: .zero, charge: charge, isotopeMassNumber: isotopeMass,
            aromatic: aromatic, chirality: chirality, explicitHydrogenCount: explicitHydrogenCount,
            substitutionCount: substitutionCount, unsaturated: unsaturated, ringBondCount: ringBondCount,
            atomClass: atomClass, atomMapNumber: atomMapNumber)
    }

    private func validateAromaticConstraints(in molecule: Molecule) throws {
        for atom in molecule.atoms where atom.aromatic {
            let degree = molecule.neighbors(of: atom.id).count
            let element = atom.element.uppercased()

            let hasTripleBond = molecule.bonds(forAtom: atom.id).contains { $0.order == .triple }
            if hasTripleBond {
                throw ChemError.parseFailed("Invalid aromatic atom '\(atom.element)' with triple bond.")
            }

            switch element {
            case "B", "C":
                if degree > 3 {
                    throw ChemError.parseFailed(
                        "Aromatic atom '\(atom.element)' exceeds valence-like degree.")
                }
            case "N", "O":
                if element == "O", degree > 2 && atom.charge <= 0 {
                    throw ChemError.parseFailed(
                        "Aromatic atom '\(atom.element)' has invalid degree without positive charge.")
                }
            case "P", "S", "SE", "AS":
                if degree > 3 && atom.charge <= 0 {
                    throw ChemError.parseFailed(
                        "Aromatic atom '\(atom.element)' has unsupported high degree.")
                }
            case "*":
                continue
            default:
                throw ChemError.parseFailed("Unsupported aromatic atom '\(atom.element)'.")
            }
        }

        let aromaticFiveRings = molecule.simpleCycles(maxSize: 5).filter { ring in
            ring.count == 5 && ring.allSatisfy { molecule.atom(id: $0)?.aromatic == true }
        }
        for ring in aromaticFiveRings {
            let ringAtoms = ring.compactMap { molecule.atom(id: $0) }
            guard ringAtoms.count == ring.count else { continue }

            let hasAromaticNitrogen = ringAtoms.contains { $0.element.uppercased() == "N" }
            guard hasAromaticNitrogen else { continue }

            let hasPyrrolicDonor = ringAtoms.contains { atom in
                let element = atom.element.uppercased()
                if let count = atom.explicitHydrogenCount, count > 0 {
                    return true
                }
                if atom.charge < 0 && ["N", "O", "S", "SE", "AS", "P"].contains(element) {
                    return true
                }
                if ["O", "S", "SE", "AS"].contains(element) {
                    return true
                }
                if element == "N" {
                    let degree = molecule.neighbors(of: atom.id).count
                    if degree > 2 {
                        return true
                    }
                }
                return false
            }

            if !hasPyrrolicDonor {
                throw ChemError.parseFailed("Aromatic five-member N-heterocycle lacks [nH]-like donor.")
            }
        }
    }

    private func annotateDirectionalDoubleBonds(in molecule: inout Molecule) throws {
        func isDirectional(_ stereo: BondStereo) -> Bool {
            switch stereo {
            case .up, .down, .upReversed, .downReversed:
                return true
            case .none, .either:
                return false
            }
        }

        for idx in molecule.bonds.indices where molecule.bonds[idx].order == .double {
            let db = molecule.bonds[idx]

            let sideA = molecule.bonds.filter { bond in
                guard bond.id != db.id, bond.order == .single, isDirectional(bond.stereo) else {
                    return false
                }
                if bond.a1 == db.a1 && bond.a2 != db.a2 { return true }
                if bond.a2 == db.a1 && bond.a1 != db.a2 { return true }
                return false
            }

            let sideB = molecule.bonds.filter { bond in
                guard bond.id != db.id, bond.order == .single, isDirectional(bond.stereo) else {
                    return false
                }
                if bond.a1 == db.a2 && bond.a2 != db.a1 { return true }
                if bond.a2 == db.a2 && bond.a1 != db.a1 { return true }
                return false
            }

            if let left = sideA.first, let right = sideB.first {
                func direction(_ bond: Bond, from center: Int) -> Int {
                    let sign = bond.stereo == .up || bond.stereo == .downReversed ? 1 : -1
                    return bond.a1 == center ? sign : -sign
                }
                for (side, center) in [(sideA, db.a1), (sideB, db.a2)] {
                    guard side.count <= 2,
                        side.count != 2 || direction(side[0], from: center) != direction(side[1], from: center)
                    else { throw ChemError.parseFailed("Conflicting geometric stereo directions.") }
                }
                // Keep directional bonds for isomeric SMILES output, and retain
                // the actual geometric relationship for non-SMILES consumers.
                molecule.bonds[idx].stereo = .either
                molecule.bonds[idx].doubleBondStereo =
                    direction(left, from: db.a1) == direction(right, from: db.a2) ? .cis : .trans
                molecule.bonds[idx].stereoReferenceAtomIDs = [
                    left.a1 == db.a1 ? left.a2 : left.a1, db.a1, db.a2,
                    right.a1 == db.a2 ? right.a2 : right.a1,
                ]
            }
        }
    }
}

extension Character {
    fileprivate var isUppercase: Bool { String(self).uppercased() == String(self) && isLetter }
    fileprivate var isLowercase: Bool { String(self).lowercased() == String(self) && isLetter }
}
