import Foundation

/// Swift counterpart of CDK's `org.openscience.cdk.smiles.SmilesGenerator`.
public final class CDKSmilesGenerator {
    public let flavor: CDKSmiFlavor

    private enum RenderEvent {
        case atom(id: Int, parent: Int?)
        case text(String)
    }

    public init(flavor: CDKSmiFlavor = .cdkDefault) {
        self.flavor = flavor
    }

    public func create(_ molecule: Molecule) -> String {
        guard !molecule.atoms.isEmpty else { return "" }
        if wantsCxOutput, molecule.atoms.contains(where: { $0.rGroupMembership != nil }) {
            // A failed family conversion must never fall back to a flattened compound.
            return (try? createPreservingMarkush(molecule)) ?? ""
        }
        let core = createCoreSmiles(molecule)
        guard let cxSuffix = createCxLayer(for: molecule, atomOutputOrder: core.atomOutputOrder)
        else {
            return core.smiles
        }
        return core.smiles + cxSuffix
    }

    /// Serializes supported family semantics, throwing instead of flattening unsupported definitions.
    public func createPreservingMarkush(_ molecule: Molecule) throws -> String {
        guard wantsCxOutput else {
            throw ChemError.parseFailed("Markush-preserving output requires CXSMILES flavor.")
        }
        guard !molecule.name.trimmingCharacters(in: .whitespacesAndNewlines).hasPrefix("|") else {
            throw ChemError.parseFailed(
                "Uninterpreted CXSMILES extensions cannot be regenerated safely.")
        }
        guard molecule.atoms.contains(where: { $0.rGroupMembership != nil }) else {
            return create(molecule)
        }
        let query = try CDKRGroupQueryManipulator.toRGroupQuery(molecule)
        var root = query.rootStructure
        var state = CDKCxSmilesState()
        for number in query.rGroupDefinitions.keys.sorted() {
            let definition = query.rGroupDefinitions[number]!
            let label = "R\(number)"
            state.rGroupOrder.append(label)
            let site = query.rGroupQueryAtoms(number).first
            let bonds = site.map { root.bonds(forAtom: $0.id) } ?? []
            let ordered =
                site?.ligandOrderingAtomIDs.map { order in
                    order.compactMap { neighbor in
                        bonds.first { $0.a1 == neighbor || $0.a2 == neighbor }
                    }
                } ?? bonds
            state.rGroupDefinitions[label] = try definition.rGroups.map { alternative in
                var fragment = alternative.group
                guard fragment.atoms.allSatisfy({ $0.rGroupLabel == nil }) else {
                    throw ChemError.parseFailed("Nested R-group CXSMILES export is not supported.")
                }
                for index in fragment.atoms.indices { fragment.atoms[index].rGroupMembership = nil }
                // APO on a real atom becomes an explicit dummy attached to that atom.
                for ordinal in 1...2 {
                    let point =
                        ordinal == 1
                        ? alternative.firstAttachmentPointAtomID
                        : alternative.secondAttachmentPointAtomID
                    guard let point, let atom = fragment.atom(id: point), atom.element != "*" else {
                        continue
                    }
                    let id = (fragment.atoms.map(\.id).max() ?? 0) + 1
                    fragment.atoms.append(
                        Atom(
                            id: id, element: "*", position: atom.position, explicitHydrogenCount: 0,
                            attachmentPoint: ordinal))
                    fragment.bonds.append(
                        Bond(
                            id: (fragment.bonds.map(\.id).max() ?? 0) + 1, a1: point, a2: id,
                            order: ordered.indices.contains(ordinal - 1)
                                ? ordered[ordinal - 1].order : .single))
                    if let index = fragment.atoms.firstIndex(where: { $0.id == point }) {
                        fragment.atoms[index].attachmentPoint = nil
                    }
                }
                if !ordered.isEmpty && alternative.firstAttachmentPointAtomID == nil {
                    throw ChemError.parseFailed(
                        "A connected R-group with missing attachment metadata cannot round-trip through CXSMILES."
                    )
                }
                fragment.cxState = nil
                return create(fragment)
            }
        }
        root.cxState = state
        root.rGroupLogicDefinitions = molecule.rGroupLogicDefinitions
        let core = createCoreSmiles(root)
        return core.smiles
            + (createCxLayer(for: root, atomOutputOrder: core.atomOutputOrder, preparedFamily: true)
                ?? "")
    }

    public func create(_ reaction: CDKReaction) -> String {
        var offset = 0
        var stereoGroups: [Int: Int] = [:]
        var hasGroup = false
        func side(_ participants: [CDKReactionParticipant]) -> String {
            participants.map { participant in
                let molecule = participant.molecule
                let core = createCoreSmiles(molecule)
                let stereoIDs = Set(CDKTetrahedralStereoPerception.centers(in: molecule).keys)
                for (index, id) in core.atomOutputOrder.enumerated() {
                    guard let atom = molecule.atom(id: id), stereoIDs.contains(id) else { continue }
                    hasGroup = hasGroup || atom.cxStereoGroup != nil
                    stereoGroups[offset + index] =
                        atom.cxStereoGroup
                        ?? CDKCxSmilesParser.encodeStereoGroup(kind: "abs", number: 0)
                }
                offset += core.atomOutputOrder.count
                return core.smiles
            }.joined(separator: ".")
        }
        let reactants = side(reaction.reactantParticipants)
        let agents = side(reaction.agentParticipants)
        let products = side(reaction.productParticipants)

        let base = reactants + ">" + agents + ">" + products
        guard wantsCxOutput else { return base }
        var cxState = reaction.cxState ?? CDKCxSmilesState()
        if hasGroup {
            cxState.racemic = false
            cxState.racemicFragments = []
            cxState.stereoGroups = stereoGroups
        }
        guard let cxSuffix = createCxLayer(from: cxState, atomOutputOrder: []) else {
            return base
        }
        return base + cxSuffix
    }

    private func createCoreSmiles(_ molecule: Molecule) -> (smiles: String, atomOutputOrder: [Int]) {
        let atomByID = Dictionary(uniqueKeysWithValues: molecule.atoms.map { ($0.id, $0) })
        let adjacency = buildAdjacency(molecule)
        let bondByEdge = buildBondLookup(molecule)
        let aromaticBondIDs =
            flavor.contains(.useAromaticSymbols) ? molecule.aromaticDisplayBondIDs() : Set<Int>()

        let components = connectedComponents(molecule, adjacency: adjacency)
        let stereoCenters =
            flavor.contains(.isomeric) ? CDKTetrahedralStereoPerception.centers(in: molecule) : [:]
        // Bracket atoms state their hydrogen count; take it from the MDL valence
        // model, as CDK does, when the input did not state one.
        var bondsByAtom: [Int: [Bond]] = [:]
        for bond in molecule.bonds {
            bondsByAtom[bond.a1, default: []].append(bond)
            bondsByAtom[bond.a2, default: []].append(bond)
        }
        var stereoHydrogens: [Int: Int] = [:]
        var plainHydrogenIDs: Set<Int> = []
        for atom in molecule.atoms {
            let atomBonds = bondsByAtom[atom.id, default: []]
            if let stated = atom.explicitHydrogenCount, stated == organicSubsetHydrogens(atom, bonds: atomBonds) {
                plainHydrogenIDs.insert(atom.id)
            }
            // Radicals and metals keep an unstated count unwritten: InChI adds
            // hydrogens only to nonmetals with their normal valence.
            if atom.explicitHydrogenCount == nil, atom.radical == nil, atom.radicalType == nil,
                Self.hydrogenBearingElements.contains(atom.element.uppercased()),
                stereoCenters[atom.id] != nil || requiresBracket(atom)
            {
                stereoHydrogens[atom.id] = CDKMDLValence.implicitHydrogens(for: atom, bonds: atomBonds)
            }
        }

        var componentStrings: [String] = []
        componentStrings.reserveCapacity(components.count)
        var atomOutputOrder: [Int] = []

        for component in components {
            let componentSet = Set(component)
            guard let root = component.min() else { continue }

            let (treeAdjacency, treeEdges) = buildTree(
                component: componentSet,
                root: root,
                adjacency: adjacency)

            let componentEdges = Set(
                bondByEdge.keys.filter {
                    componentSet.contains($0.a) && componentSet.contains($0.b)
                }
            )
            let ringEdges = componentEdges.subtracting(treeEdges)
            let ringNumbers = assignRingNumbers(to: ringEdges)
            let preorder = writtenOrder(root: root, treeAdjacency: treeAdjacency)
            let directionalMarks =
                flavor.contains(.isomeric)
                ? doubleBondDirectionalMarks(
                    preorder: preorder, treeEdges: treeEdges,
                    adjacency: adjacency, bondByEdge: bondByEdge)
                : [:]

            var ringClosuresByAtom: [Int: [RingClosure]] = [:]
            for edge in ringEdges {
                guard let bond = bondByEdge[edge], let ringNumber = ringNumbers[edge] else {
                    continue
                }
                let symbol = bondToken(
                    bond, atomByID: atomByID, aromaticBondIDs: aromaticBondIDs,
                    directionalMarks: directionalMarks)
                // A directional mark is read from the atom that carries it toward the
                // partner, so it is written once, at the closing (later) atom.
                let closing = (preorder[edge.a] ?? 0) > (preorder[edge.b] ?? 0) ? edge.a : edge.b
                let isDirectional = directionalMarks[bond.id] != nil
                ringClosuresByAtom[edge.a, default: []].append(
                    RingClosure(
                        number: ringNumber,
                        bondSymbol: isDirectional && edge.a != closing ? "" : symbol,
                        partner: edge.b)
                )
                ringClosuresByAtom[edge.b, default: []].append(
                    RingClosure(
                        number: ringNumber,
                        bondSymbol: isDirectional && edge.b != closing ? "" : symbol,
                        partner: edge.a)
                )
            }

            for atomID in ringClosuresByAtom.keys {
                ringClosuresByAtom[atomID]?.sort { lhs, rhs in
                    if lhs.number != rhs.number { return lhs.number < rhs.number }
                    return lhs.partner < rhs.partner
                }
            }

            var visitedTreeAtoms: Set<Int> = []
            let rendered = renderTreeAtom(
                root,
                parent: nil,
                treeAdjacency: treeAdjacency,
                ringClosuresByAtom: ringClosuresByAtom,
                bondByEdge: bondByEdge,
                atomByID: atomByID,
                aromaticBondIDs: aromaticBondIDs,
                directionalMarks: directionalMarks,
                stereoCenters: stereoCenters,
                stereoHydrogens: stereoHydrogens,
                plainHydrogenIDs: plainHydrogenIDs,
                atomOutputOrder: &atomOutputOrder,
                visited: &visitedTreeAtoms)
            componentStrings.append(rendered)
        }

        return (componentStrings.joined(separator: "."), atomOutputOrder)
    }

    private var wantsCxOutput: Bool {
        flavor.contains(.cxsmiles) || !flavor.intersection(.cxAll).isEmpty
    }

    private func createCxLayer(
        for molecule: Molecule, atomOutputOrder: [Int], preparedFamily: Bool = false
    ) -> String? {
        guard wantsCxOutput else { return nil }

        let atomIDs = atomOutputOrder.isEmpty ? molecule.atoms.map(\.id) : atomOutputOrder
        let atomIndexByID = Dictionary(
            uniqueKeysWithValues: atomIDs.enumerated().map { ($0.element, $0.offset) })
        let atomByID = Dictionary(uniqueKeysWithValues: molecule.atoms.map { ($0.id, $0) })
        let orderedBonds = molecule.bonds.sorted { $0.id < $1.id }
        let bondIndexByID = Dictionary(
            uniqueKeysWithValues: orderedBonds.enumerated().map { ($1.id, $0) })

        var state = molecule.cxState ?? CDKCxSmilesState()
        if !preparedFamily {
            state.rGroupDefinitions = [:]
            state.rGroupOrder = []
        }
        state.rGroupLogic = molecule.rGroupLogicDefinitions.filter {
            $0.value.source != .inferredDefault
        }

        let generatedCoordinateBonds = Dictionary(
            grouping: orderedBonds.compactMap { bond -> (Int, Int)? in
                guard let referenceAtomID = bond.coordinateBondReferenceAtomID,
                    let atomIndex = atomIndexByID[referenceAtomID],
                    let bondIndex = bondIndexByID[bond.id]
                else { return nil }
                return (atomIndex, bondIndex)
            }, by: \.0
        )
        .mapValues { entries in entries.map(\.1).sorted() }
        if !generatedCoordinateBonds.isEmpty {
            state.coordinateBonds = generatedCoordinateBonds
        }

        if shouldEmitAtomLabels {
            state.atomLabels = [:]
            for atomID in atomIDs {
                guard let atom = atomByID[atomID],
                    let outputIndex = atomIndexByID[atomID],
                    let label = cxAtomLabel(for: atom)
                else { continue }
                state.atomLabels[outputIndex] = label
            }
        }

        if shouldEmitAtomValues {
            state.atomValues = [:]
            for atomID in atomIDs {
                guard let atom = atomByID[atomID],
                    let outputIndex = atomIndexByID[atomID],
                    let value = atom.atomValue
                else { continue }
                state.atomValues[outputIndex] = value
            }
        }

        if shouldEmitCoordinates(for: molecule) {
            state.atomCoordinates = atomIDs.compactMap { atomID in
                guard let atom = atomByID[atomID] else { return nil }
                return CxCoordinate(
                    x: atom.position.x,
                    y: atom.position.y,
                    z: atom.zPosition ?? 0)
            }
            state.has3DCoordinates = state.atomCoordinates.contains { abs($0.z) > 0.000_000_1 }
        }

        if shouldEmitRadicals {
            state.atomRadicals = [:]
            for atomID in atomIDs {
                guard let atom = atomByID[atomID],
                    let outputIndex = atomIndexByID[atomID],
                    let radicalType = atom.radicalType ?? radicalType(for: atom.radical)
                else { continue }
                state.atomRadicals[outputIndex] = radicalType
            }
        }

        if shouldEmitLigandOrdering {
            state.ligandOrdering = [:]
            // `@`/`@@` are written for the SMILES neighbor order, so a tetrahedral
            // center's stored ligand order must not be emitted as `LO`.
            let stereoIDs = Set(CDKTetrahedralStereoPerception.centers(in: molecule).keys)
            for atomID in atomIDs {
                guard let atom = atomByID[atomID],
                    let outputIndex = atomIndexByID[atomID],
                    let orderingIDs = atom.ligandOrderingAtomIDs,
                    !stereoIDs.contains(atomID)
                else { continue }
                let orderingIndices = orderingIDs.compactMap { atomIndexByID[$0] }
                guard !orderingIndices.isEmpty else { continue }
                state.ligandOrdering[outputIndex] = orderingIndices
            }
        }

        if shouldEmitEnhancedStereo {
            state.stereoGroups = [:]
            for atomID in atomIDs {
                guard let atom = atomByID[atomID],
                    let outputIndex = atomIndexByID[atomID],
                    let group = atom.cxStereoGroup
                else { continue }
                state.stereoGroups[outputIndex] = group
            }

            if !state.stereoGroups.isEmpty && !state.racemic {
                let groupedIndices = Set(state.stereoGroups.keys)
                let stereoIDs = Set(CDKTetrahedralStereoPerception.centers(in: molecule).keys)
                for atomID in atomIDs {
                    guard stereoIDs.contains(atomID),
                        let outputIndex = atomIndexByID[atomID],
                        !groupedIndices.contains(outputIndex)
                    else { continue }
                    state.stereoGroups[outputIndex] = CDKCxSmilesParser.encodeStereoGroup(
                        kind: "abs", number: 0)
                }
            }
        }

        if shouldEmitMulticenter {
            state.positionalVariations = [:]
            for sgroup in molecule.sgroups where sgroup.kind == .extMulticenter {
                guard let beginID = sgroup.atomIDs.first,
                    let beginIndex = atomIndexByID[beginID]
                else { continue }
                let endpointIndices = sgroup.atomIDs.dropFirst().compactMap { atomIndexByID[$0] }
                guard !endpointIndices.isEmpty else { continue }
                state.positionalVariations[beginIndex] = endpointIndices
            }
        }

        if shouldEmitPolymer || shouldEmitDataSgroups {
            var generatedSgroups: [CDKCxSmilesState.SgroupDefinition] = []
            for sgroup in molecule.sgroups
            where sgroup.kind == .structureRepeatUnit || sgroup.kind == .polymer
                || sgroup.kind == .data
            {
                switch sgroup.kind {
                case .data:
                    if shouldEmitDataSgroups {
                        generatedSgroups.append(
                            .init(
                                kind: .data,
                                atomIndices: sgroup.atomIDs.compactMap { atomIndexByID[$0] },
                                dataFieldName: sgroup.dataFieldName,
                                dataValue: sgroup.dataValue,
                                dataOperator: sgroup.dataOperator,
                                dataUnit: sgroup.dataUnit,
                                dataTag: sgroup.dataTag)
                        )
                    }
                case .structureRepeatUnit, .polymer:
                    generatedSgroups.append(
                        .init(
                            kind: .polymer,
                            keyword: sgroup.keyword ?? defaultPolymerKeyword(for: sgroup),
                            atomIndices: sgroup.atomIDs.compactMap { atomIndexByID[$0] },
                            subscriptText: sgroup.subscriptText,
                            superscriptText: sgroup.connectivity ?? sgroup.superscriptText,
                            childIndices: sgroup.childGroupIndices)
                    )
                case .extMulticenter, .generic:
                    break
                }
            }
            state.sgroups = generatedSgroups
        }

        return createCxLayer(from: state, atomOutputOrder: atomIDs)
    }

    private func createCxLayer(from state: CDKCxSmilesState, atomOutputOrder: [Int]) -> String? {
        var layers: [String] = []

        if shouldEmitFragmentGroups, !state.fragmentGroups.isEmpty {
            let groups = state.fragmentGroups.map { $0.map(String.init).joined(separator: ".") }
                .joined(
                    separator: ",")
            layers.append("f:\(groups)")
        }

        if shouldEmitAtomLabels,
            let layer = serializeAtomMetadata(state.atomLabels, prefix: "$", suffix: "$")
        {
            layers.append(layer)
        }

        if shouldEmitAtomValues,
            let layer = serializeAtomMetadata(state.atomValues, prefix: "$_AV:", suffix: "$")
        {
            layers.append(layer)
        }

        if shouldEmitEnhancedStereo {
            if state.racemic {
                layers.append("r")
            } else {
                if !state.racemicFragments.isEmpty {
                    layers.append(
                        "r:" + state.racemicFragments.map(String.init).joined(separator: ","))
                }
                layers.append(contentsOf: serializeStereoGroups(state.stereoGroups))
            }
        } else if state.racemic {
            layers.append("r")
        } else if !state.racemicFragments.isEmpty {
            layers.append("r:" + state.racemicFragments.map(String.init).joined(separator: ","))
        }

        if shouldEmitCoordinates, let layer = serializeCoordinates(state.atomCoordinates) {
            layers.append(layer)
        }

        if shouldEmitCoordinateBonds,
            let coordinateBonds = state.coordinateBonds,
            !coordinateBonds.isEmpty
        {
            let entries = coordinateBonds.keys.sorted().flatMap { atomIndex in
                coordinateBonds[atomIndex, default: []].sorted().map { "\(atomIndex).\($0)" }
            }
            if !entries.isEmpty {
                layers.append("C:" + entries.joined(separator: ","))
            }
        }

        if shouldEmitMulticenter, !state.positionalVariations.isEmpty {
            let entries = state.positionalVariations.keys.sorted().compactMap { key -> String? in
                guard let values = state.positionalVariations[key], !values.isEmpty else {
                    return nil
                }
                return "\(key):" + values.map(String.init).joined(separator: ".")
            }
            if !entries.isEmpty {
                layers.append("m:" + entries.joined(separator: ","))
            }
        }

        if shouldEmitLigandOrdering, !state.ligandOrdering.isEmpty {
            let entries = state.ligandOrdering.keys.sorted().compactMap { key -> String? in
                guard let values = state.ligandOrdering[key], !values.isEmpty else { return nil }
                return "\(key):" + values.map(String.init).joined(separator: ".")
            }
            if !entries.isEmpty {
                layers.append("LO:" + entries.joined(separator: ","))
            }
        }

        if shouldEmitPolymer || shouldEmitDataSgroups, !state.sgroups.isEmpty {
            for sgroup in state.sgroups {
                switch sgroup.kind {
                case .polymer:
                    guard shouldEmitPolymer else { continue }
                    let keyword = sgroup.keyword ?? "n"
                    let atomList = sgroup.atomIndices.map(String.init).joined(separator: ",")
                    let subscriptText = escapeCxText(sgroup.subscriptText ?? keyword)
                    let superscriptText = escapeCxText(sgroup.superscriptText ?? "")
                    layers.append("Sg:\(keyword):\(atomList):\(subscriptText):\(superscriptText)")
                case .data:
                    guard shouldEmitDataSgroups else { continue }
                    let atomList = sgroup.atomIndices.map(String.init).joined(separator: ",")
                    let field = escapeCxText(sgroup.dataFieldName ?? "")
                    let value = escapeCxText(sgroup.dataValue ?? "")
                    let op = escapeCxText(sgroup.dataOperator ?? "")
                    let unit = escapeCxText(sgroup.dataUnit ?? "")
                    var layer = "SgD:\(atomList):\(field):\(value)"
                    if !op.isEmpty || !unit.isEmpty {
                        layer += ":\(op)"
                        if !unit.isEmpty {
                            layer += ":\(unit)"
                        }
                    } else {
                        layer += "::"
                    }
                    layers.append(layer)
                }
            }

            let hierarchyEntries = state.sgroups.enumerated().compactMap {
                index, sgroup -> String? in
                guard !sgroup.childIndices.isEmpty else { return nil }
                return "\(index):"
                    + sgroup.childIndices.sorted().map(String.init).joined(separator: ".")
            }
            if !hierarchyEntries.isEmpty {
                layers.append("SgH:" + hierarchyEntries.joined(separator: ","))
            }
        }

        if shouldEmitRadicals, !state.atomRadicals.isEmpty {
            let grouped = Dictionary(grouping: state.atomRadicals) { $0.value }
            for radicalType in grouped.keys.sorted(by: { $0.rawValue < $1.rawValue }) {
                let atomIndices = grouped[radicalType, default: []]
                    .map(\.key)
                    .sorted()
                    .map(String.init)
                    .joined(separator: ",")
                layers.append("^\(radicalType.rawValue):\(atomIndices)")
            }
        }

        if shouldEmitRGroups, !state.rGroupDefinitions.isEmpty {
            let orderedLabels =
                !state.rGroupOrder.isEmpty
                ? state.rGroupOrder : state.rGroupDefinitions.keys.sorted()
            let definitions = orderedLabels.compactMap { label -> String? in
                guard let values = state.rGroupDefinitions[label], !values.isEmpty else {
                    return nil
                }
                return "_\(label)=" + values.map { "{\($0)}" }.joined(separator: ",")
            }
            if !definitions.isEmpty {
                layers.append("RG:" + definitions.joined(separator: ","))
            }
        }

        if shouldEmitRGroups, let logic = state.rGroupLogic, !logic.isEmpty {
            let entries = logic.keys.sorted().map { number in
                let rule = logic[number]!
                let required =
                    rule.requiredRGroupNumber == 0 ? "" : "_R\(rule.requiredRGroupNumber)"
                return "_R\(number):\(required);\(rule.restH ? "H" : "");\(rule.occurrence)"
            }
            layers.append("LOG={" + entries.joined(separator: ".") + "}")
        }

        guard !layers.isEmpty else { return nil }
        return " |" + layers.joined(separator: ",") + "|"
    }

    private var shouldEmitAtomLabels: Bool {
        flavor.contains(.cxsmiles) || flavor.contains(.cxAtomLabel) || flavor.contains(.cxRGroups)
    }

    private var shouldEmitAtomValues: Bool {
        flavor.contains(.cxsmiles) || flavor.contains(.cxAtomValue)
    }

    private var shouldEmitCoordinates: Bool {
        flavor.contains(.cxsmiles) || flavor.contains(.cxCoordinates)
    }

    private func shouldEmitCoordinates(for molecule: Molecule) -> Bool {
        if molecule.cxState?.atomCoordinates.isEmpty == false {
            return true
        }
        if flavor.contains(.cxCoordinates) {
            return molecule.atoms.contains { $0.zPosition != nil }
        }
        return false
    }

    private var shouldEmitMulticenter: Bool {
        flavor.contains(.cxsmiles) || flavor.contains(.cxMulticenter)
    }

    private var shouldEmitPolymer: Bool {
        flavor.contains(.cxsmiles) || flavor.contains(.cxPolymer)
    }

    private var shouldEmitRadicals: Bool {
        flavor.contains(.cxsmiles) || flavor.contains(.cxRadical)
    }

    private var shouldEmitFragmentGroups: Bool {
        flavor.contains(.cxsmiles) || flavor.contains(.cxFragmentGroup)
    }

    private var shouldEmitLigandOrdering: Bool {
        flavor.contains(.cxsmiles) || flavor.contains(.cxLigandOrder)
    }

    private var shouldEmitEnhancedStereo: Bool {
        flavor.contains(.cxsmiles) || flavor.contains(.cxEnhancedStereo)
    }

    private var shouldEmitDataSgroups: Bool {
        flavor.contains(.cxsmiles) || flavor.contains(.cxDataSgroups)
    }

    private var shouldEmitRGroups: Bool {
        flavor.contains(.cxsmiles) || flavor.contains(.cxRGroups)
    }

    private var shouldEmitCoordinateBonds: Bool {
        flavor.contains(.cxsmiles) || flavor.contains(.cxCoordinateBonds)
    }

    private struct EdgeKey: Hashable, Comparable {
        let a: Int
        let b: Int

        init(_ u: Int, _ v: Int) {
            a = min(u, v)
            b = max(u, v)
        }

        static func < (lhs: EdgeKey, rhs: EdgeKey) -> Bool {
            if lhs.a != rhs.a { return lhs.a < rhs.a }
            return lhs.b < rhs.b
        }
    }

    private struct RingClosure {
        let number: Int
        let bondSymbol: String
        let partner: Int
    }

    private struct TreeBuildFrame {
        let atomID: Int
        let neighbors: [Int]
        var nextIndex: Int
    }

    private func buildAdjacency(_ molecule: Molecule) -> [Int: [Int]] {
        var map: [Int: Set<Int>] = [:]
        for atom in molecule.atoms {
            map[atom.id] = []
        }
        for bond in molecule.bonds {
            map[bond.a1, default: []].insert(bond.a2)
            map[bond.a2, default: []].insert(bond.a1)
        }
        return map.mapValues { Array($0).sorted() }
    }

    private func buildBondLookup(_ molecule: Molecule) -> [EdgeKey: Bond] {
        var lookup: [EdgeKey: Bond] = [:]
        for bond in molecule.bonds {
            lookup[EdgeKey(bond.a1, bond.a2)] = bond
        }
        return lookup
    }

    private func connectedComponents(
        _ molecule: Molecule,
        adjacency: [Int: [Int]]
    ) -> [[Int]] {
        var visited: Set<Int> = []
        var components: [[Int]] = []

        for atomID in molecule.atoms.map(\.id).sorted() {
            if visited.contains(atomID) { continue }

            var stack = [atomID]
            var component: [Int] = []
            visited.insert(atomID)

            while let node = stack.popLast() {
                component.append(node)
                for neighbor in adjacency[node, default: []] where !visited.contains(neighbor) {
                    visited.insert(neighbor)
                    stack.append(neighbor)
                }
            }

            component.sort()
            components.append(component)
        }

        components.sort { lhs, rhs in
            (lhs.first ?? Int.max) < (rhs.first ?? Int.max)
        }

        return components
    }

    private func buildTree(
        component: Set<Int>,
        root: Int,
        adjacency: [Int: [Int]]
    ) -> (adjacency: [Int: [Int]], edges: Set<EdgeKey>) {
        var treeAdjacency: [Int: [Int]] = [:]
        var treeEdges: Set<EdgeKey> = []
        var visited: Set<Int> = []

        func componentNeighbors(of atomID: Int) -> [Int] {
            adjacency[atomID, default: []]
                .filter { component.contains($0) }
                .sorted()
        }

        visited.insert(root)
        var stack: [TreeBuildFrame] = [
            TreeBuildFrame(atomID: root, neighbors: componentNeighbors(of: root), nextIndex: 0)
        ]

        while var frame = stack.popLast() {
            guard frame.nextIndex < frame.neighbors.count else {
                continue
            }

            let neighbor = frame.neighbors[frame.nextIndex]
            frame.nextIndex += 1
            if frame.nextIndex < frame.neighbors.count {
                stack.append(frame)
            }

            guard !visited.contains(neighbor) else {
                continue
            }

            visited.insert(neighbor)
            treeAdjacency[frame.atomID, default: []].append(neighbor)
            treeAdjacency[neighbor, default: []].append(frame.atomID)
            treeEdges.insert(EdgeKey(frame.atomID, neighbor))
            stack.append(
                TreeBuildFrame(
                    atomID: neighbor,
                    neighbors: componentNeighbors(of: neighbor),
                    nextIndex: 0))
        }

        for atomID in component {
            treeAdjacency[atomID, default: []].sort()
        }

        return (treeAdjacency, treeEdges)
    }

    /// Atom positions in written order: a preorder walk with children ascending,
    /// matching `renderTreeAtom`, which writes branches before the last child.
    private func writtenOrder(root: Int, treeAdjacency: [Int: [Int]]) -> [Int: Int] {
        var parentOf: [Int: Int] = [:]
        var preorder: [Int: Int] = [:]
        var stack = [root]
        while let atomID = stack.popLast() {
            preorder[atomID] = preorder.count
            let children = treeAdjacency[atomID, default: []]
                .filter { $0 != parentOf[atomID] }
                .sorted()
            for child in children { parentOf[child] = atomID }
            stack.append(contentsOf: children.reversed())
        }
        return preorder
    }

    /// Assigns `/` and `\` to single bonds so that every defined cis/trans double bond
    /// in the component is written with its configuration.
    ///
    /// A mark is read from the earlier written atom to the later one. For a
    /// double-bond atom `a` and a marked neighbor `x`, the neighbor's side is the
    /// mark when `x` is written before `a` and the inverted mark otherwise. Neighbors on
    /// the same atom take opposite sides; across the double bond, cis neighbors
    /// share a side. These pairwise parities are solved together so conjugated
    /// systems share carrier bonds consistently. A double bond without a single
    /// bond on each side, or whose parities conflict with another,
    /// is written without a configuration rather than with a wrong one.
    private func doubleBondDirectionalMarks(
        preorder: [Int: Int],
        treeEdges: Set<EdgeKey>,
        adjacency: [Int: [Int]],
        bondByEdge: [EdgeKey: Bond]
    ) -> [Int: String] {

        struct StereoDoubleBond {
            let a: Int
            let b: Int
            /// +1 when the reference neighbors are cis, -1 when trans.
            let parity: Int
            let referenceA: Int
            let referenceB: Int
        }

        func carrierBond(_ atom: Int, _ neighbor: Int) -> Bond? {
            guard let bond = bondByEdge[EdgeKey(atom, neighbor)],
                bond.order == .single, bond.queryType == nil
            else { return nil }
            return bond
        }

        var candidates: [StereoDoubleBond] = []
        for (_, bond) in bondByEdge.sorted(by: { $0.key < $1.key }) {
            guard bond.order == .double,
                let configuration = bond.doubleBondStereo,
                let references = bond.stereoReferenceAtomIDs, references.count == 4
            else { continue }
            let a: Int
            let b: Int
            let referenceA: Int
            let referenceB: Int
            if references[1] == bond.a1 && references[2] == bond.a2 {
                (a, b, referenceA, referenceB) = (bond.a1, bond.a2, references[0], references[3])
            } else if references[1] == bond.a2 && references[2] == bond.a1 {
                (a, b, referenceA, referenceB) = (bond.a2, bond.a1, references[0], references[3])
            } else {
                continue
            }
            let neighborsA = adjacency[a, default: []]
            let neighborsB = adjacency[b, default: []]
            guard neighborsA.contains(referenceA), neighborsB.contains(referenceB),
                referenceA != b, referenceB != a
            else { continue }
            candidates.append(
                StereoDoubleBond(
                    a: a, b: b, parity: configuration == .cis ? 1 : -1,
                    referenceA: referenceA, referenceB: referenceB))
        }
        guard !candidates.isEmpty else { return [:] }

        func neighborSide(_ atom: Int, _ neighbor: Int, _ entry: StereoDoubleBond) -> Int {
            // Relative side of `neighbor` versus the reference neighbor on `atom`.
            let reference = atom == entry.a ? entry.referenceA : entry.referenceB
            return neighbor == reference ? 1 : -1
        }

        func direction(of neighbor: Int, at atom: Int) -> Int {
            // Tree marks are written before the child; ring-closure marks at the
            // later atom. Either way the mark reads from the earlier atom.
            (preorder[neighbor] ?? 0) < (preorder[atom] ?? 0) ? 1 : -1
        }

        var active = candidates.map { entry in
            [entry.a, entry.b].allSatisfy { atom in
                adjacency[atom, default: []].contains { neighbor in
                    neighbor != (atom == entry.a ? entry.b : entry.a) && carrierBond(atom, neighbor) != nil
                }
            }
        }

        while true {
            // Choose one carrier per side, preferring the stored reference neighbor.
            var carriers: Set<Int> = []
            for (index, entry) in candidates.enumerated() where active[index] {
                for (atom, other, reference) in [
                    (entry.a, entry.b, entry.referenceA), (entry.b, entry.a, entry.referenceB),
                ] {
                    let options = adjacency[atom, default: []].filter {
                        $0 != other && carrierBond(atom, $0) != nil
                    }
                    let chosen = options.contains(reference) ? reference : options.min()!
                    carriers.insert(carrierBond(atom, chosen)!.id)
                }
            }

            // Parity union-find over marked bonds: value(e) = value(root) * parity(e).
            var parent: [Int: Int] = [:]
            var parityToParent: [Int: Int] = [:]
            func find(_ id: Int) -> (root: Int, parity: Int) {
                guard let next = parent[id], next != id else { return (id, 1) }
                let result = find(next)
                let parity = parityToParent[id, default: 1] * result.parity
                parent[id] = result.root
                parityToParent[id] = parity
                return (result.root, parity)
            }
            func unite(_ first: Int, _ second: Int, _ product: Int) -> Bool {
                let (rootFirst, parityFirst) = find(first)
                let (rootSecond, paritySecond) = find(second)
                if rootFirst == rootSecond { return parityFirst * paritySecond == product }
                parent[rootSecond] = rootFirst
                parityToParent[rootSecond] = parityFirst * paritySecond * product
                return true
            }

            var conflict: Int?
            outer: for (index, entry) in candidates.enumerated() where active[index] {
                // Every marked bond at either end is read for this double bond.
                var sides: [(bond: Int, side: Int)] = []
                for (atom, other) in [(entry.a, entry.b), (entry.b, entry.a)] {
                    for neighbor in adjacency[atom, default: []] where neighbor != other {
                        guard let bond = carrierBond(atom, neighbor), carriers.contains(bond.id) else {
                            continue
                        }
                        // side = direction * mark; express sides relative to the
                        // reference neighbor of `a`, folding in the configuration.
                        var relative = direction(of: neighbor, at: atom) * neighborSide(atom, neighbor, entry)
                        if atom == entry.b { relative *= entry.parity }
                        sides.append((bond.id, relative))
                    }
                }
                guard let first = sides.first else { continue }
                for other in sides.dropFirst() where !unite(first.bond, other.bond, first.side * other.side) {
                    conflict = index
                    break outer
                }
            }

            if let conflict {
                active[conflict] = false
                continue
            }

            // Give each component's earliest written bond a forward slash.
            let bondsByID = Dictionary(uniqueKeysWithValues: bondByEdge.values.map { ($0.id, $0) })
            func writtenPosition(_ bondID: Int) -> Int {
                guard let bond = bondsByID[bondID] else { return Int.max }
                return max(preorder[bond.a1] ?? Int.max, preorder[bond.a2] ?? Int.max)
            }
            let ordered = carriers.sorted { lhs, rhs in
                let l = writtenPosition(lhs)
                let r = writtenPosition(rhs)
                return l != r ? l < r : lhs < rhs
            }
            var rootMark: [Int: Int] = [:]
            var marks: [Int: String] = [:]
            for bondID in ordered {
                let (componentRoot, parity) = find(bondID)
                if rootMark[componentRoot] == nil {
                    rootMark[componentRoot] = parity
                }
                marks[bondID] = rootMark[componentRoot]! * parity == 1 ? "/" : "\\"
            }
            return marks
        }
    }

    private func assignRingNumbers(to ringEdges: Set<EdgeKey>) -> [EdgeKey: Int] {
        var assignments: [EdgeKey: Int] = [:]
        var next = 1

        for edge in ringEdges.sorted() {
            assignments[edge] = next
            next += 1
            if next > 99 { next = 1 }
        }

        return assignments
    }

    private func renderTreeAtom(
        _ atomID: Int,
        parent: Int?,
        treeAdjacency: [Int: [Int]],
        ringClosuresByAtom: [Int: [RingClosure]],
        bondByEdge: [EdgeKey: Bond],
        atomByID: [Int: Atom],
        aromaticBondIDs: Set<Int>,
        directionalMarks: [Int: String],
        stereoCenters: [Int: CDKTetrahedralStereo],
        stereoHydrogens: [Int: Int],
        plainHydrogenIDs: Set<Int>,
        atomOutputOrder: inout [Int],
        visited: inout Set<Int>
    ) -> String {
        var out = ""
        var stack: [RenderEvent] = [.atom(id: atomID, parent: parent)]

        while let event = stack.popLast() {
            switch event {
            case .text(let text):
                out += text

            case .atom(let atomID, let parent):
                visited.insert(atomID)
                atomOutputOrder.append(atomID)

                guard let atom = atomByID[atomID] else { continue }

                let children = treeAdjacency[atomID, default: []]
                    .filter { $0 != parent }
                    .sorted()
                let closures = ringClosuresByAtom[atomID] ?? []

                // Neighbors in written order: the preceding atom, the implicit
                // hydrogen or lone pair, ring closures, then branches.
                var stereoToken: String?
                if let center = stereoCenters[atomID] {
                    var order = parent.map { [$0] } ?? []
                    if center.ligands.contains(atomID) { order.append(atomID) }
                    order += closures.map(\.partner) + children
                    if let anticlockwise = center.isAnticlockwise(listing: order) {
                        stereoToken = anticlockwise ? "@" : "@@"
                    }
                }
                out += atomToken(
                    atom, stereo: stereoToken, hydrogens: stereoHydrogens[atomID],
                    defaultHydrogens: plainHydrogenIDs.contains(atomID))

                for closure in closures {
                    out += closure.bondSymbol + ringToken(closure.number)
                }

                guard let mainChild = children.last else {
                    continue
                }

                var pending: [RenderEvent] = []
                for childID in children.dropLast() {
                    let edge = EdgeKey(atomID, childID)
                    guard let bond = bondByEdge[edge] else { continue }

                    pending.append(.text("("))
                    pending.append(
                        .text(
                            bondToken(
                                bond, atomByID: atomByID, aromaticBondIDs: aromaticBondIDs,
                                directionalMarks: directionalMarks))
                    )
                    pending.append(.atom(id: childID, parent: atomID))
                    pending.append(.text(")"))
                }

                let edge = EdgeKey(atomID, mainChild)
                if let bond = bondByEdge[edge] {
                    pending.append(
                        .text(
                            bondToken(
                                bond, atomByID: atomByID, aromaticBondIDs: aromaticBondIDs,
                                directionalMarks: directionalMarks))
                    )
                    pending.append(.atom(id: mainChild, parent: atomID))
                }

                stack.append(contentsOf: pending.reversed())
            }
        }

        return out
    }

    private func ringToken(_ number: Int) -> String {
        if number < 10 {
            return "\(number)"
        }
        return "%\(number)"
    }

    /// `stereo` is the `@`/`@@` mark for the written neighbor order; a marked
    /// atom is bracketed. `hydrogens` is the count for a bracket atom without
    /// a stated one.
    private func atomToken(
        _ atom: Atom, stereo: String? = nil, hydrogens: Int? = nil, defaultHydrogens: Bool = false
    ) -> String {
        if cxAtomLabel(for: atom) != nil {
            return "*"
        }

        if atom.queryType != nil || atom.atomList != nil {
            return "*"
        }

        let element = atom.element.trimmingCharacters(in: .whitespacesAndNewlines)
        if element == "*" {
            return "*"
        }

        let plain = plainSymbol(for: atom)
        if stereo == nil, !requiresBracket(atom, statedHydrogensAreDefault: defaultHydrogens), let plain {
            return plain
        }

        var token = "["

        if flavor.contains(.isomeric), let isotope = atom.isotopeMassNumber {
            token += "\(isotope)"
        }

        token += bracketElementSymbol(for: atom)

        if let stereo { token += stereo }
        if let h = atom.explicitHydrogenCount {
            token += hydrogenToken(h)
        } else if let hydrogens, hydrogens > 0 {
            token += hydrogenToken(hydrogens)
        }

        if atom.charge != 0 {
            token += chargeToken(atom.charge)
        }

        token += "]"
        return token
    }

    private func cxAtomLabel(for atom: Atom) -> String? {
        if atom.isUnresolvedPseudoAtom { return atom.element }
        if let attachmentPoint = atom.attachmentPoint {
            return "_AP\(attachmentPoint)"
        }

        if let rGroupLabel = atom.rGroupLabel {
            if rGroupLabel == 0,
                atom.element.trimmingCharacters(in: .whitespacesAndNewlines).uppercased() == "R"
            {
                return "R"
            }
            return "R\(rGroupLabel)"
        }

        let element = atom.element.trimmingCharacters(in: .whitespacesAndNewlines)
        guard !element.isEmpty, element != "*" else { return nil }

        let uppercase = element.uppercased()
        if CDKMarkushStructure.elementSymbols.contains(element) {
            return nil
        }
        if uppercase == "R" || uppercase == "R#" {
            return element
        }
        return element
    }

    private func radicalType(for radicalCount: Int?) -> CxRadicalType? {
        switch radicalCount {
        case 1:
            return .monovalent
        case 2:
            return .divalent
        case 3:
            return .trivalent
        default:
            return nil
        }
    }

    private func defaultPolymerKeyword(for sgroup: MoleculeSgroup) -> String {
        switch sgroup.kind {
        case .structureRepeatUnit:
            return "n"
        case .polymer:
            return "gen"
        case .data, .extMulticenter, .generic:
            return "gen"
        }
    }

    private func serializeAtomMetadata(
        _ values: [Int: String],
        prefix: String,
        suffix: String
    ) -> String? {
        guard !values.isEmpty else { return nil }
        let lastIndex = values.keys.max() ?? -1
        guard lastIndex >= 0 else { return nil }
        let entries = (0...lastIndex).map { index in
            values[index].map(escapeCxText) ?? ""
        }
        return prefix + entries.joined(separator: ";") + suffix
    }

    private func serializeCoordinates(_ coordinates: [CxCoordinate]) -> String? {
        guard !coordinates.isEmpty else { return nil }
        let tuples = coordinates.map { coord in
            let x = formatCxNumber(coord.x)
            let y = formatCxNumber(coord.y)
            let z = formatCxNumber(coord.z)
            return "\(x),\(y),\(z)"
        }
        return "(" + tuples.joined(separator: ";") + ")"
    }

    private func serializeStereoGroups(_ stereoGroups: [Int: Int]) -> [String] {
        guard !stereoGroups.isEmpty else { return [] }
        let grouped = Dictionary(grouping: stereoGroups) { $0.value }
        let sortedEntries = grouped.compactMap { encoded, pairs -> (kind: String, atoms: [Int])? in
            guard let decoded = CDKCxSmilesParser.decodeStereoGroup(encoded) else { return nil }
            return (decoded.kind, pairs.map(\.key).sorted())
        }

        guard !sortedEntries.isEmpty else { return [] }

        if sortedEntries.allSatisfy({ $0.kind == "abs" }) {
            return []
        }

        if sortedEntries.count == 1,
            sortedEntries.first?.kind == "and"
        {
            return ["r"]
        }

        let ordered = sortedEntries.sorted { lhs, rhs in
            (lhs.atoms.first ?? Int.max) < (rhs.atoms.first ?? Int.max)
        }

        var nextAndNumber = 1
        var nextOrNumber = 1
        return ordered.compactMap { entry in
            let atoms = entry.atoms.map(String.init).joined(separator: ",")
            switch entry.kind {
            case "abs":
                return atoms.isEmpty ? nil : "a:\(atoms)"
            case "or":
                defer { nextOrNumber += 1 }
                return atoms.isEmpty ? nil : "o\(nextOrNumber):\(atoms)"
            case "and":
                defer { nextAndNumber += 1 }
                return atoms.isEmpty ? nil : "&\(nextAndNumber):\(atoms)"
            default:
                return nil
            }
        }
    }

    private func escapeCxText(_ text: String) -> String {
        var out = ""
        for scalar in text.unicodeScalars {
            switch scalar {
            case ":":
                out += "&#58;"
            case "\n":
                out += "&#10;"
            case "$":
                out += "&#36;"
            case "'":
                out += "&#39;"
            default:
                out += String(scalar)
            }
        }
        return out
    }

    private func formatCxNumber(_ value: Double) -> String {
        if abs(value) < 0.000_000_1 {
            return ""
        }
        let rounded = (value * 1000).rounded() / 1000
        let string = String(rounded)
        if string.hasSuffix(".0") {
            return String(string.dropLast(2))
        }
        return string
    }

    /// A stated hydrogen count that equals the organic-subset default does not
    /// need a bracket.
    private func requiresBracket(_ atom: Atom, statedHydrogensAreDefault: Bool = false) -> Bool {
        if atom.queryType != nil || atom.atomList != nil { return true }
        if atom.charge != 0 { return true }
        if atom.explicitHydrogenCount != nil, !statedHydrogensAreDefault { return true }
        if atom.radical != nil || atom.radicalType != nil { return true }
        if flavor.contains(.isomeric), atom.isotopeMassNumber != nil { return true }
        return plainSymbol(for: atom) == nil
    }

    private static let hydrogenBearingElements: Set<String> = [
        "B", "C", "N", "O", "F", "SI", "P", "S", "CL", "AS", "SE", "BR", "TE", "I",
    ]

    /// Hydrogens a non-aromatic organic-subset atom has when written without a
    /// bracket, or nil for atoms that must be bracketed anyway.
    private func organicSubsetHydrogens(_ atom: Atom, bonds: [Bond]) -> Int? {
        guard !atom.aromatic, atom.charge == 0, atom.isotopeMassNumber == nil, atom.radical == nil else {
            return nil
        }
        let valences: [Int]
        switch atom.element.uppercased() {
        case "B": valences = [3]
        case "C": valences = [4]
        case "N", "P": valences = [3, 5]
        case "O": valences = [2]
        case "S": valences = [2, 4, 6]
        case "F", "CL", "BR", "I": valences = [1]
        default: return nil
        }
        guard bonds.allSatisfy({ $0.order != .aromatic && $0.coordinateBondReferenceAtomID == nil }) else {
            return nil
        }
        let sum = bonds.reduce(0) { $0 + Int($1.order.valenceContribution) }
        guard let valence = valences.first(where: { $0 >= sum }) else { return 0 }
        return valence - sum
    }

    private func plainSymbol(for atom: Atom) -> String? {
        let upper = atom.element.uppercased()
        if upper == "*" {
            return "*"
        }

        let aromaticEnabled = flavor.contains(.useAromaticSymbols)
        if aromaticEnabled && atom.aromatic {
            switch upper {
            case "B", "C", "N", "O", "P", "S":
                return upper.lowercased()
            case "SE":
                return "se"
            case "AS":
                return "as"
            default:
                return nil
            }
        }

        switch upper {
        case "B", "C", "N", "O", "P", "S", "F", "CL", "BR", "I":
            return normalizedElementSymbol(upper)
        default:
            return nil
        }
    }

    private func bracketElementSymbol(for atom: Atom) -> String {
        let upper = atom.element.uppercased()
        if upper == "*" { return "*" }

        if flavor.contains(.useAromaticSymbols), atom.aromatic {
            switch upper {
            case "B", "C", "N", "O", "P", "S":
                return upper.lowercased()
            case "SE":
                return "se"
            case "AS":
                return "as"
            default:
                break
            }
        }

        return normalizedElementSymbol(upper)
    }

    private func normalizedElementSymbol(_ upper: String) -> String {
        guard let first = upper.first else { return upper }
        let head = String(first)
        let tail = String(upper.dropFirst()).lowercased()
        return head + tail
    }

    private func hydrogenToken(_ count: Int) -> String {
        if count <= 0 {
            return "H0"
        }
        if count == 1 {
            return "H"
        }
        return "H\(count)"
    }

    private func chargeToken(_ charge: Int) -> String {
        if charge == 1 { return "+" }
        if charge == -1 { return "-" }

        let sign = charge > 0 ? "+" : "-"
        let magnitude = abs(charge)
        if magnitude <= 3 {
            return String(repeating: sign, count: magnitude)
        }
        return "\(sign)\(magnitude)"
    }

    private func bondToken(
        _ bond: Bond,
        atomByID: [Int: Atom],
        aromaticBondIDs: Set<Int>,
        directionalMarks: [Int: String]
    ) -> String {
        if bond.queryType != nil {
            return "-"
        }

        switch bond.order {
        case .single:
            // Directional marks are derived from the double-bond configuration.
            // `bond.stereo` holds depiction wedges, which have no SMILES spelling.
            if let mark = directionalMarks[bond.id] {
                return mark
            }

            if flavor.contains(.useAromaticSymbols), aromaticBondIDs.contains(bond.id) {
                let leftAromatic = atomByID[bond.a1]?.aromatic == true
                let rightAromatic = atomByID[bond.a2]?.aromatic == true
                if leftAromatic && rightAromatic {
                    return ""
                }
            }

            return ""

        case .double:
            return "="

        case .triple:
            return "#"

        case .aromatic:
            if flavor.contains(.useAromaticSymbols) {
                let leftAromatic = atomByID[bond.a1]?.aromatic == true
                let rightAromatic = atomByID[bond.a2]?.aromatic == true
                if leftAromatic && rightAromatic {
                    return ""
                }
            }
            return ":"
        }
    }
}

/// Factory facade mirroring CDK-style generator construction patterns.
public final class CDKSmilesGeneratorFactory: @unchecked Sendable {
    public static let shared = CDKSmilesGeneratorFactory()

    private init() {}

    public func newSmilesGenerator(flavor: CDKSmiFlavor = .cdkDefault) -> CDKSmilesGenerator {
        CDKSmilesGenerator(flavor: flavor)
    }
}
