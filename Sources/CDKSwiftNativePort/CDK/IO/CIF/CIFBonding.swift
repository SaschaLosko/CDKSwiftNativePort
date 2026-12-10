import Foundation

/// Bonds for coordinate-only structures, from interatomic distances.
enum CIFBonding {
    struct Site {
        var element: String
        var position: CIFVector
        /// Alternative-position label; sites with different labels never bond.
        var alternative: String = ""
    }

    /// Covalent radii in ångströms (Cordero et al., 2008).
    private static let radii: [String: Double] = [
        "H": 0.31, "D": 0.31, "He": 0.28, "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66,
        "F": 0.57, "Ne": 0.58, "Na": 1.66, "Mg": 1.41, "Al": 1.21, "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02,
        "Ar": 1.06, "K": 2.03, "Ca": 1.76, "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.50, "Fe": 1.42,
        "Co": 1.38, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22, "Ga": 1.22, "Ge": 1.20, "As": 1.19, "Se": 1.20, "Br": 1.20,
        "Kr": 1.16, "Rb": 2.20, "Sr": 1.95, "Y": 1.90, "Zr": 1.75, "Nb": 1.64, "Mo": 1.54, "Tc": 1.47, "Ru": 1.46,
        "Rh": 1.42, "Pd": 1.39, "Ag": 1.45, "Cd": 1.44, "In": 1.42, "Sn": 1.39, "Sb": 1.39, "Te": 1.38, "I": 1.39,
        "Xe": 1.40, "Cs": 2.44, "Ba": 2.15, "La": 2.07, "Ce": 2.04, "Pr": 2.03, "Nd": 2.01, "Pm": 1.99, "Sm": 1.98,
        "Eu": 1.98, "Gd": 1.96, "Tb": 1.94, "Dy": 1.92, "Ho": 1.92, "Er": 1.89, "Tm": 1.90, "Yb": 1.87, "Lu": 1.87,
        "Hf": 1.75, "Ta": 1.70, "W": 1.62, "Re": 1.51, "Os": 1.44, "Ir": 1.41, "Pt": 1.36, "Au": 1.36, "Hg": 1.32,
        "Tl": 1.45, "Pb": 1.46, "Bi": 1.48, "Po": 1.40, "Th": 2.06, "Pa": 2.00, "U": 1.96, "Np": 1.90, "Pu": 1.87,
        "Am": 1.80, "Cm": 1.69,
    ]

    private static let nonmetals: Set<String> = [
        "H", "D", "He", "B", "C", "N", "O", "F", "Ne", "Si", "P", "S", "Cl", "Ar", "Ge", "As", "Se", "Br", "Kr",
        "Te", "I", "Xe",
    ]
    /// Alkali and heavy alkaline-earth cations are ions in practice, so their contacts are not drawn as bonds.
    private static let ionic: Set<String> = ["Na", "K", "Rb", "Cs", "Ca", "Sr", "Ba"]
    private static let monovalent: Set<String> = ["H", "D", "F"]

    static func isMetal(_ element: String) -> Bool {
        element != "*" && !nonmetals.contains(element)
    }

    static func isKnownElement(_ element: String) -> Bool { radii[element] != nil }

    /// The longest distance at which the two elements count as bonded; 0 when they never do.
    static func reach(_ a: String, _ b: String) -> Double {
        if ionic.contains(a) || ionic.contains(b) { return 0 }
        if monovalent.contains(a), monovalent.contains(b) { return 0 }
        let sum = (radii[a] ?? 1.5) + (radii[b] ?? 1.5)
        if a == "H" || a == "D" || b == "H" || b == "D" { return sum + 0.3 }
        return sum + (isMetal(a) && isMetal(b) ? 0.1 : 0.4)
    }

    static let longestReach = 4.5

    /// Index pairs of bonded sites, found through a spatial grid.
    static func bonds(_ sites: [Site]) -> [(Int, Int)] {
        struct Cell: Hashable {
            let x: Int
            let y: Int
            let z: Int
        }
        // Only metals reach further than 2.9 Å.
        let cellSize = sites.contains { isMetal($0.element) } ? longestReach : 2.9
        func index(_ value: Double) -> Int {
            let scaled = (value / cellSize).rounded(.down)
            return scaled.isFinite ? Int(max(-1e15, min(1e15, scaled))) : 0
        }
        func cell(_ p: CIFVector) -> Cell { Cell(x: index(p.x), y: index(p.y), z: index(p.z)) }
        var grid: [Cell: [Int]] = [:]
        for (index, site) in sites.enumerated() { grid[cell(site.position), default: []].append(index) }
        // No real structure packs this many atoms into one cell; such a pile is left unbonded rather
        // than searched pair by pair.
        grid = grid.filter { $0.value.count <= 96 }

        var found: [(a: Int, b: Int, distance: Double)] = []
        for (index, site) in sites.enumerated() {
            let home = cell(site.position)
            for dx in -1...1 {
                for dy in -1...1 {
                    for dz in -1...1 {
                        for other in grid[Cell(x: home.x + dx, y: home.y + dy, z: home.z + dz)] ?? []
                        where other > index {
                            let candidate = sites[other]
                            if !site.alternative.isEmpty, !candidate.alternative.isEmpty,
                                site.alternative != candidate.alternative
                            {
                                continue
                            }
                            let distance = (site.position - candidate.position).length
                            if distance > 0.4, distance <= reach(site.element, candidate.element) {
                                found.append((index, other, distance))
                            }
                        }
                    }
                }
            }
        }

        // The shortest contacts win, so a hydrogen or fluorine keeps only its nearest neighbor.
        found.sort { ($0.distance, $0.a, $0.b) < ($1.distance, $1.a, $1.b) }
        var degree = [Int](repeating: 0, count: sites.count)
        var accepted: [(Int, Int)] = []
        for bond in found {
            func isFull(_ index: Int) -> Bool { degree[index] >= 1 && monovalent.contains(sites[index].element) }
            if isFull(bond.a) || isFull(bond.b) { continue }
            degree[bond.a] += 1
            degree[bond.b] += 1
            accepted.append((bond.a, bond.b))
        }
        return accepted.sorted { ($0.0, $0.1) < ($1.0, $1.1) }
    }
}
