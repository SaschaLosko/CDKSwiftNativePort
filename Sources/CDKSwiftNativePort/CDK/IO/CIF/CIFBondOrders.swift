import Foundation

/// Bond orders and formal charges for structures whose source records coordinates only.
///
/// Coordination numbers set how many multiple bonds each atom still needs; bond lengths decide where
/// they may go; a matching then places them so that as many atoms as possible are satisfied.
struct CIFBondOrders {
    let elements: [String]
    let positions: [CIFVector]
    /// Bonded index pairs with their order.
    private(set) var orders: [BondOrder]
    private(set) var charges: [Int]

    private struct Edge {
        let bond: Int
        let other: Int
        let length: Double
    }

    private let bonds: [(Int, Int)]
    private let fixed: Set<Int>
    /// Neighbors other than metals, which do not count toward the valence.
    private var edges: [[Edge]]
    private var bondedToMetal: [Bool]
    private var missing: [Int]
    private var resolved: [Bool]

    /// - Parameters:
    ///   - fixed: atoms whose bonds already have their orders.
    ///   - hydrogensPresent: whether the structure locates its hydrogens. Charges are derived only
    ///     then, since an open valence is otherwise as likely to be a missing hydrogen.
    init(
        elements: [String], positions: [CIFVector], bonds: [(Int, Int)], orders: [BondOrder], charges: [Int],
        fixed: Set<Int> = [], hydrogensPresent: Bool
    ) {
        self.elements = elements
        self.positions = positions
        self.bonds = bonds
        self.orders = orders
        self.charges = charges
        self.fixed = fixed
        edges = Array(repeating: [], count: elements.count)
        bondedToMetal = Array(repeating: false, count: elements.count)
        resolved = Array(repeating: false, count: elements.count)
        missing = Array(repeating: 0, count: elements.count)
        for (index, bond) in bonds.enumerated() {
            let metalA = CIFBonding.isMetal(elements[bond.0])
            let metalB = CIFBonding.isMetal(elements[bond.1])
            if metalB { bondedToMetal[bond.0] = true }
            if metalA { bondedToMetal[bond.1] = true }
            guard !metalA, !metalB else { continue }
            let length = (positions[bond.0] - positions[bond.1]).length
            edges[bond.0].append(Edge(bond: index, other: bond.1, length: length))
            edges[bond.1].append(Edge(bond: index, other: bond.0, length: length))
        }
        for index in elements.indices {
            if fixed.contains(index) {
                resolved[index] = true
            } else {
                missing[index] = missingBonds(index)
            }
        }
        assignHypervalentCenters()
        assignNitrogenOxides()
        assignLinearChains()
        assignDoubleBonds(hydrogensPresent: hydrogensPresent)
        if hydrogensPresent { assignCharges() }
        assignIsolatedIons()
    }

    // MARK: - Valence

    private func missingBonds(_ index: Int) -> Int {
        let degree = edges[index].count
        switch elements[index] {
        case "C":
            if degree == 3 { return 1 }
            if degree == 2 { return isLinear(index) ? 2 : 1 }
            return degree == 1 ? (edges[index][0].length < 1.22 ? 2 : 1) : 0
        case "N":
            if degree == 2 { return isLinear(index) ? 2 : 1 }
            return degree == 1 ? (edges[index][0].length < 1.20 ? 2 : 1) : 0
        case "O", "S", "Se", "Te":
            return degree == 1 ? 1 : 0
        default:
            return 0
        }
    }

    private func isLinear(_ index: Int) -> Bool {
        guard edges[index].count == 2 else { return false }
        let u = positions[edges[index][0].other] - positions[index]
        let v = positions[edges[index][1].other] - positions[index]
        let cosine = CIFVector.dot(u, v) / (u.length * v.length)
        return cosine < -0.94
    }

    /// The longest distance at which a pair can still hold a double bond, per unordered element pair.
    private static let doubleBondLimits: [String: Double] = [
        "C-C": 1.46, "C-N": 1.40, "C-O": 1.32, "C-S": 1.76, "C-Se": 1.90, "N-N": 1.37, "N-O": 1.30, "N-S": 1.64,
        "N-P": 1.62, "C-P": 1.72, "O-S": 1.53, "O-P": 1.56, "P-S": 2.03, "P-Se": 2.15, "Cl-O": 1.55, "Br-O": 1.70,
        "I-O": 1.85, "O-Se": 1.72, "As-O": 1.72, "S-S": 1.95,
    ]

    private func canBeDouble(_ a: Int, _ b: Int, _ length: Double) -> Bool {
        let key = elements[a] < elements[b] ? "\(elements[a])-\(elements[b])" : "\(elements[b])-\(elements[a])"
        guard let limit = Self.doubleBondLimits[key] else { return false }
        return length <= limit
    }

    private mutating func set(_ edge: Edge, _ order: BondOrder, from index: Int) {
        orders[edge.bond] = order
        let count = order == .triple ? 2 : 1
        missing[index] = max(0, missing[index] - count)
        missing[edge.other] = max(0, missing[edge.other] - count)
    }

    private func isTerminalAcceptor(_ edge: Edge) -> Bool {
        ["O", "S", "Se"].contains(elements[edge.other]) && edges[edge.other].count == 1 && missing[edge.other] > 0
            && !resolved[edge.other]
    }

    // MARK: - Passes

    /// Sulfones, phosphates, perchlorates and similar.
    private mutating func assignHypervalentCenters() {
        for index in elements.indices where !resolved[index] {
            let degree = edges[index].count
            let wanted: Int
            switch elements[index] {
            case "S", "Se", "Te": wanted = degree == 4 ? 2 : degree == 3 ? 1 : 0
            case "P", "As": wanted = degree == 4 ? 1 : 0
            case "Cl", "Br", "I": wanted = degree >= 2 ? degree - 1 : 0
            default: wanted = 0
            }
            guard wanted > 0 else { continue }
            let acceptors = edges[index].filter { isTerminalAcceptor($0) }.sorted { $0.length < $1.length }
            for edge in acceptors.prefix(wanted) where canBeDouble(index, edge.other, edge.length) {
                set(edge, .double, from: index)
            }
            guard acceptors.isEmpty else { continue }
            let imine = edges[index].filter {
                elements[$0.other] == "N" && missing[$0.other] > 0 && canBeDouble(index, $0.other, $0.length)
            }
            .min { $0.length < $1.length }
            if let imine { set(imine, .double, from: index) }
        }
    }

    /// Nitro groups, nitrates and N-oxides, written with separated charges.
    private mutating func assignNitrogenOxides() {
        for index in elements.indices where elements[index] == "N" && !resolved[index] {
            guard edges[index].count >= 3 else { continue }
            let oxygens = edges[index].filter { elements[$0.other] == "O" && isTerminalAcceptor($0) }
                .sorted { $0.length < $1.length }
            guard let nearest = oxygens.first else { continue }
            charges[index] = 1
            resolved[index] = true
            var separated = oxygens[...]
            if oxygens.count >= 2 {
                set(nearest, .double, from: index)
                separated = oxygens.dropFirst()
            } else if edges[index].count == 3 {
                missing[index] = 1
            }
            for edge in separated {
                charges[edge.other] = -1
                missing[edge.other] = 0
                resolved[edge.other] = true
            }
        }
    }

    /// Triple bonds and cumulated double bonds.
    private mutating func assignLinearChains() {
        for index in elements.indices where missing[index] == 2 {
            let partner = edges[index].filter { missing[$0.other] == 2 && $0.length < 1.25 }
                .min { $0.length < $1.length }
            guard let partner, orders[partner.bond] == .single else { continue }
            set(partner, .triple, from: index)
        }
        for index in elements.indices where missing[index] == 2 {
            for edge in edges[index].sorted(by: { $0.length < $1.length })
            where missing[index] > 0 && missing[edge.other] > 0 && orders[edge.bond] == .single
                && canBeDouble(index, edge.other, edge.length)
            {
                set(edge, .double, from: index)
                if elements[index] == "N", missing[index] == 0 { charges[index] = 1 }
            }
        }
    }

    private mutating func assignDoubleBonds(hydrogensPresent: Bool) {
        var partners: [[Int]] = Array(repeating: [], count: elements.count)
        var bondIndex: [[Int: Int]] = Array(repeating: [:], count: elements.count)
        var ranked: [(a: Int, b: Int, excess: Double)] = []
        func isOpen(_ index: Int) -> Bool { missing[index] > 0 }
        /// A three-coordinate nitrogen can take part as an iminium or pyridinium.
        func isOptional(_ index: Int) -> Bool {
            hydrogensPresent && elements[index] == "N" && edges[index].count == 3 && charges[index] == 0
                && !resolved[index]
        }
        /// A one-coordinate oxygen or sulfur is as likely an anion or a metal's donor as a carbonyl.
        func isTerminalChalcogen(_ index: Int) -> Bool {
            edges[index].count == 1 && ["O", "S", "Se"].contains(elements[index])
        }
        for (index, bond) in bonds.enumerated() where orders[index] == .single {
            let (a, b) = bond
            guard isOpen(a) || isOpen(b), isOpen(a) || isOptional(a), isOpen(b) || isOptional(b) else { continue }
            let length = (positions[a] - positions[b]).length
            guard canBeDouble(a, b, length), !isShortAmine(a, b, length, hydrogensPresent),
                !isShortAmine(b, a, length, hydrogensPresent)
            else { continue }
            partners[a].append(b)
            partners[b].append(a)
            bondIndex[a][b] = index
            bondIndex[b][a] = index
            let excess = length - typicalAromaticLength(a, b)
            guard isOpen(a), isOpen(b) else { continue }
            // Only a clearly short bond to a terminal oxygen or sulfur is taken at once.
            if isTerminalChalcogen(a) || isTerminalChalcogen(b), excess > 0 { continue }
            ranked.append((a, b, excess))
        }
        ranked.sort { ($0.excess, $0.a, $0.b) < ($1.excess, $1.a, $1.b) }

        // The shortest bonds first, then alternating paths for the atoms left over: among the atoms
        // that need a double bond, then to terminal oxygens and sulfurs, then to nitrogens that
        // become cations.
        var mate = [Int?](repeating: nil, count: elements.count)
        for pair in ranked where mate[pair.a] == nil && mate[pair.b] == nil {
            mate[pair.a] = pair.b
            mate[pair.b] = pair.a
        }
        for stage in 0...2 {
            func isEnd(_ index: Int) -> Bool {
                if isOpen(index) { return stage > 0 || !isTerminalChalcogen(index) }
                return stage == 2 && isOptional(index)
            }
            for start in elements.indices where isOpen(start) && mate[start] == nil && !bondedToMetal[start] {
                if stage == 0, isTerminalChalcogen(start) { continue }
                if stage == 2, elements[start] != "C" { continue }
                var budget = 4_000
                var path: [Int] = []
                var visited: Set<Int> = []
                /// Looks for an alternating path from `node`, which has no partner yet, to another such atom.
                func extend(_ node: Int, depth: Int = 0) -> Bool {
                    budget -= 1
                    // The depth bound keeps the search within a small thread stack.
                    guard budget > 0, depth < 128 else { return false }
                    visited.insert(node)
                    defer { visited.remove(node) }
                    for next in partners[node] where !visited.contains(next) {
                        if mate[next] == nil {
                            if isEnd(next) {
                                path += [node, next]
                                return true
                            }
                        } else if let after = mate[next], !visited.contains(after) {
                            visited.insert(next)
                            defer { visited.remove(next) }
                            if extend(after, depth: depth + 1) {
                                path += [node, next]
                                return true
                            }
                        }
                    }
                    return false
                }
                guard extend(start) else { continue }
                for pair in stride(from: 0, to: path.count, by: 2) {
                    mate[path[pair]] = path[pair + 1]
                    mate[path[pair + 1]] = path[pair]
                }
            }
        }
        for (a, partner) in mate.enumerated() {
            guard let b = partner, a < b, let bond = bondIndex[a][b] else { continue }
            orders[bond] = .double
            for atom in [a, b] {
                if missing[atom] > 0 { missing[atom] -= 1 } else if elements[atom] == "N" { charges[atom] = 1 }
            }
        }
    }

    /// Without hydrogens an amino nitrogen looks like an imine; only a short bond makes it one.
    private func isShortAmine(_ nitrogen: Int, _ other: Int, _ length: Double, _ hydrogensPresent: Bool) -> Bool {
        !hydrogensPresent && elements[nitrogen] == "N" && elements[other] == "C" && edges[nitrogen].count == 1
            && length > 1.31
    }

    private func typicalAromaticLength(_ a: Int, _ b: Int) -> Double {
        switch Set([elements[a], elements[b]]) {
        case ["C"]: return 1.39
        case ["C", "N"]: return 1.34
        case ["C", "O"]: return 1.29
        case ["C", "S"]: return 1.72
        default: return 1.35
        }
    }

    private mutating func assignCharges() {
        // A bond to a metal stands for the charge of the donor atom.
        for index in elements.indices where !resolved[index] && charges[index] == 0 && !bondedToMetal[index] {
            let degree = edges[index].count
            switch elements[index] {
            case "O", "S", "Se":
                if degree == 1, missing[index] > 0, elements[edges[index][0].other] != "H" { charges[index] = -1 }
                if degree == 3, orderSum(index) == 3 { charges[index] = 1 }
            case "N":
                if degree == 2, missing[index] > 0, orderSum(index) == 2 { charges[index] = -1 }
                if orderSum(index) == 4 { charges[index] = 1 }
            case "P", "As":
                if degree == 4, orderSum(index) == 4 { charges[index] = 1 }
                if degree == 6 { charges[index] = -1 }
            case "B":
                if degree == 4 { charges[index] = -1 }
            default:
                break
            }
        }
    }

    private mutating func assignIsolatedIons() {
        var bonded = [Bool](repeating: false, count: elements.count)
        for bond in bonds {
            bonded[bond.0] = true
            bonded[bond.1] = true
        }
        for index in elements.indices where !bonded[index] && charges[index] == 0 {
            switch elements[index] {
            case "F", "Cl", "Br", "I": charges[index] = -1
            case "Li", "Na", "K", "Rb", "Cs": charges[index] = 1
            case "Mg", "Ca", "Sr", "Ba": charges[index] = 2
            default: break
            }
        }
    }

    private func orderSum(_ index: Int) -> Int {
        edges[index].reduce(0) { $0 + orders[$1.bond].rawValue }
    }
}

extension CIFBondOrders {
    /// Double bonds of the standard residues, as atom-name pairs.
    static let standardResidues: [String: Set<[String]>] = {
        let backbone: [[String]] = [["C", "O"]]
        let sideChains: [String: [[String]]] = [
            "ALA": [], "CYS": [], "GLY": [], "ILE": [], "LEU": [], "LYS": [], "MET": [], "MSE": [], "PRO": [],
            "SER": [], "THR": [], "VAL": [],
            "ARG": [["CZ", "NH2"]], "ASN": [["CG", "OD1"]], "ASP": [["CG", "OD1"]], "GLN": [["CD", "OE1"]],
            "GLU": [["CD", "OE1"]], "HIS": [["CD2", "CG"], ["CE1", "ND1"]],
            "PHE": [["CD1", "CG"], ["CD2", "CE2"], ["CE1", "CZ"]],
            "TYR": [["CD1", "CG"], ["CD2", "CE2"], ["CE1", "CZ"]],
            "TRP": [["CD1", "CG"], ["CD2", "CE2"], ["CE3", "CZ3"], ["CH2", "CZ2"]],
        ]
        let adenine = [["C8", "N7"], ["C4", "C5"], ["C6", "N1"], ["C2", "N3"]]
        let guanine = [["C8", "N7"], ["C4", "C5"], ["C6", "O6"], ["C2", "N3"]]
        let cytosine = [["C2", "O2"], ["C4", "N3"], ["C5", "C6"]]
        let uracil = [["C2", "O2"], ["C4", "O4"], ["C5", "C6"]]
        var result: [String: Set<[String]>] = [:]
        for (residue, pairs) in sideChains { result[residue] = Set(backbone + pairs) }
        for (residue, pairs) in [
            "A": adenine, "DA": adenine, "G": guanine, "DG": guanine, "C": cytosine, "DC": cytosine, "U": uracil,
            "DU": uracil, "T": uracil, "DT": uracil,
        ] {
            result[residue] = Set(pairs + [["OP1", "P"]])
        }
        return result
    }()
}
