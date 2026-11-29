import Foundation

#if canImport(CoreGraphics)
    import CoreGraphics
#endif

/// A tetrahedral stereocenter in SMILES terms: looking from `ligands[0]`, the
/// other three ligands run anticlockwise when `anticlockwise` is true (`@`) and
/// clockwise otherwise (`@@`). The center's own ID stands for its implicit
/// hydrogen or lone pair.
public struct CDKTetrahedralStereo: Hashable, Sendable {
    public let center: Int
    public let ligands: [Int]
    public let anticlockwise: Bool

    public init(center: Int, ligands: [Int], anticlockwise: Bool) {
        self.center = center
        self.ligands = ligands
        self.anticlockwise = anticlockwise
    }

    /// The winding of the same configuration with the ligands listed in `order`,
    /// which must be a permutation of `ligands`.
    public func isAnticlockwise(listing order: [Int]) -> Bool? {
        guard order.count == 4, ligands.count == 4, Set(ligands).count == 4, Set(order) == Set(ligands) else {
            return nil
        }
        var permutation = order.compactMap { ligands.firstIndex(of: $0) }
        var swaps = 0
        for index in permutation.indices {
            while permutation[index] != index {
                permutation.swapAt(index, permutation[index])
                swaps += 1
            }
        }
        return swaps % 2 == 0 ? anticlockwise : !anticlockwise
    }
}

/// Tetrahedral stereochemistry of a structure, following CDK's
/// `StereoElementFactory` and `Stereocenters` (2.14.1).
///
/// Drawn wedges on structures with their own 2D coordinates take precedence,
/// as CDK's molfile readers do. Otherwise a stored atom configuration with its
/// ligand order (SMILES, InChI, CML and CTfile parity input) is used.
public enum CDKTetrahedralStereoPerception {
    public static func centers(in molecule: Molecule) -> [Int: CDKTetrahedralStereo] {
        let graph = Graph(molecule)
        var result: [Int: CDKTetrahedralStereo] = [:]
        let useWedges = molecule.coordinatesAreGenerated != true
        for atom in molecule.atoms {
            if useWedges, let perceived = fromWedges(atom.id, graph: graph) {
                result[atom.id] = perceived
            } else if let stored = stored(atom, graph: graph) {
                result[atom.id] = stored
            }
        }
        return result
    }

    // MARK: Stored configurations

    private static func stored(_ atom: Atom, graph: Graph) -> CDKTetrahedralStereo? {
        guard atom.chirality != .none, let order = atom.ligandOrderingAtomIDs, order.count == 4 else {
            return nil
        }
        var expected = Set(graph.neighbors[atom.id, default: []])
        if expected.count == 3 { expected.insert(atom.id) }
        guard order.count == 4, Set(order) == expected, expected.count == 4 else { return nil }
        // `clockwise` is the internal name of the SMILES `@` configuration.
        return CDKTetrahedralStereo(center: atom.id, ligands: order, anticlockwise: atom.chirality == .clockwise)
    }

    // MARK: 2D wedges

    private static func fromWedges(_ center: Int, graph: Graph) -> CDKTetrahedralStereo? {
        fromWedgesWithVolume(center, graph: graph)?.stereo
    }

    /// The configuration and the magnitude of the signed volume that decided it.
    private static func fromWedgesWithVolume(
        _ center: Int, graph: Graph
    ) -> (stereo: CDKTetrahedralStereo, volume: Double)? {
        guard isTetracoordinate(center, graph: graph) else { return nil }
        let neighbors = graph.neighbors[center, default: []]
        guard neighbors.count == 3 || neighbors.count == 4, Set(neighbors).count == neighbors.count else {
            return nil
        }

        var ligands = neighbors
        var elevations: [Int] = []
        var nonplanar = false
        for neighbor in neighbors {
            guard let bond = graph.bond(center, neighbor) else { return nil }
            if bond.stereo == .either { return nil }
            let elevation = elevationOf(center, bond)
            elevations.append(elevation)
            if elevation != 0 { nonplanar = true }
        }
        if neighbors.count == 3 {
            ligands.append(center)
            elevations.append(0)
        }

        if !nonplanar {
            // A hashed wedge with its wide end at this atom is read as pointing
            // away from it, unless the narrow end is another possible
            // stereocenter, which makes the drawing ambiguous.
            for (index, neighbor) in neighbors.enumerated() {
                guard let bond = graph.bond(center, neighbor) else { continue }
                switch bond.stereo {
                case .down, .downReversed:
                    if isTetracoordinate(neighbor, graph: graph) { return nil }
                    elevations[index] = -1
                    nonplanar = true
                case .up, .upReversed:
                    return nil
                default:
                    break
                }
            }
        }
        guard nonplanar, let focus = graph.position[center] else { return nil }

        var points: [CGPoint] = []
        for ligand in ligands {
            guard let point = graph.position[ligand] else { return nil }
            points.append(unitVector(from: focus, to: point))
        }
        let determinant = signedVolume(points, elevations)
        guard abs(determinant) > 1e-12 else { return nil }
        // CDK: a positive volume is ANTI_CLOCKWISE (`@`) for the neighbor order.
        return (
            CDKTetrahedralStereo(center: center, ligands: ligands, anticlockwise: determinant > 0),
            abs(determinant)
        )
    }

    /// The configuration wedges and coordinates give for `center`, if any, and
    /// how clearly: the volume is small when the drawing is close to ambiguous.
    /// Used to choose wedges that encode a configuration.
    static func perceivedFromWedges(
        _ center: Int, in molecule: Molecule
    ) -> (stereo: CDKTetrahedralStereo, volume: Double)? {
        fromWedgesWithVolume(center, graph: Graph(molecule))
    }

    private static func elevationOf(_ focus: Int, _ bond: Bond) -> Int {
        switch bond.stereo {
        case .up: bond.a1 == focus ? 1 : 0
        case .upReversed: bond.a2 == focus ? 1 : 0
        case .down: bond.a1 == focus ? -1 : 0
        case .downReversed: bond.a2 == focus ? -1 : 0
        default: 0
        }
    }

    private static func unitVector(from: CGPoint, to: CGPoint) -> CGPoint {
        let dx = Double(to.x - from.x)
        let dy = Double(to.y - from.y)
        let length = (dx * dx + dy * dy).squareRoot()
        guard length > 0 else { return .zero }
        return CGPoint(x: dx / length, y: dy / length)
    }

    private static func signedVolume(_ points: [CGPoint], _ elevations: [Int]) -> Double {
        func det(_ a: CGPoint, _ b: CGPoint, _ c: CGPoint) -> Double {
            Double((a.x - c.x) * (b.y - c.y) - (a.y - c.y) * (b.x - c.x))
        }
        let (p1, p2, p3, p4) = (points[0], points[1], points[2], points[3])
        let volume =
            Double(elevations[0]) * det(p2, p3, p4) - Double(elevations[1]) * det(p1, p3, p4)
            + Double(elevations[2]) * det(p1, p2, p4) - Double(elevations[3]) * det(p1, p2, p3)
        // CDK takes only the sign; its 0.1 threshold applies to double bonds.
        return volume
    }

    // MARK: Candidate centers (Stereocenters.supportedType, no symmetry check)

    private static func isTetracoordinate(_ id: Int, graph: Graph) -> Bool {
        guard let atom = graph.atoms[id] else { return false }
        let neighbors = graph.neighbors[id, default: []]
        let implicitH = graph.implicitHydrogens[id, default: 0]
        let x = neighbors.count + implicitH
        guard x == 4 || (x == 3 && implicitH == 0), implicitH <= 1 else { return false }
        var h = implicitH
        var valence = implicitH
        for neighbor in neighbors {
            guard let bond = graph.bond(id, neighbor) else { return false }
            if let other = graph.atoms[neighbor], other.element.uppercased() == "H", other.isotopeMassNumber == nil {
                h += 1
            }
            switch bond.order {
            case .single: valence += 1
            case .double: valence += 2
            default: return false
            }
        }
        let q = atom.charge
        switch CDKDescriptorSupport.canonicalElementSymbol(atom.element) {
        case "B": return q == -1 && valence == 4 && x == 4
        case "C", "Si", "Ge": return valence == 4 && q == 0 && x == 4
        case "Sn": return q == 0 && valence == 4 && x == 4
        case "N":
            if x == 4 && h == 0 && (q == 0 && valence == 5 || q == 1 && valence == 4) { return true }
            if x == 3 && h == 0 && valence == 3 && q == 0 {
                return graph.inThreeMemberRing(id) || graph.isBridgehead(id)
            }
            return false
        case "P":
            if x == 4 && (q == 0 && valence == 5 && h == 0 || q == 1 && valence == 4) { return true }
            if x == 3 && q == 0 && valence == 3 && h == 0 { return true }
            return sulfurLike(q: q, valence: valence, x: x, h: h)
        case "S", "Se": return sulfurLike(q: q, valence: valence, x: x, h: h)
        case "As": return x == 4 && q == 1 && valence == 4
        default: return false
        }
    }

    private static func sulfurLike(q: Int, valence: Int, x: Int, h: Int) -> Bool {
        guard h == 0 else { return false }
        if q == 0 { return (valence == 4 && x == 3) || (valence == 6 && x == 4) }
        if q == 1 { return (valence == 3 && x == 3) || (valence == 5 && x == 4) }
        return false
    }

    /// Indexed view of a molecule for repeated neighbor and bond lookups.
    private struct Graph {
        var atoms: [Int: Atom] = [:]
        var neighbors: [Int: [Int]] = [:]
        var bondsByPair: [Int64: Bond] = [:]
        var position: [Int: CGPoint] = [:]
        var implicitHydrogens: [Int: Int] = [:]
        let ringBondKeys: Set<Int64>

        init(_ molecule: Molecule) {
            for atom in molecule.atoms {
                atoms[atom.id] = atom
                position[atom.id] = atom.position
            }
            for bond in molecule.bonds {
                neighbors[bond.a1, default: []].append(bond.a2)
                neighbors[bond.a2, default: []].append(bond.a1)
                bondsByPair[Self.key(bond.a1, bond.a2)] = bond
            }
            var bondsByAtom: [Int: [Bond]] = [:]
            for bond in molecule.bonds {
                bondsByAtom[bond.a1, default: []].append(bond)
                bondsByAtom[bond.a2, default: []].append(bond)
            }
            for atom in molecule.atoms where atom.element.uppercased() != "H" {
                implicitHydrogens[atom.id] =
                    atom.explicitHydrogenCount.map { max(0, $0) }
                    ?? CDKMDLValence.implicitHydrogens(for: atom, bonds: bondsByAtom[atom.id, default: []])
            }
            ringBondKeys = Self.ringBonds(neighbors: neighbors, bonds: molecule.bonds)
        }

        static func key(_ a: Int, _ b: Int) -> Int64 {
            let low = Int64(min(a, b))
            let high = Int64(max(a, b))
            return (high << 32) | (low & 0xFFFF_FFFF)
        }

        func bond(_ a: Int, _ b: Int) -> Bond? { bondsByPair[Self.key(a, b)] }

        func inThreeMemberRing(_ id: Int) -> Bool {
            let adjacent = Set(neighbors[id, default: []])
            return adjacent.contains { neighbor in
                neighbors[neighbor, default: []].contains { adjacent.contains($0) }
            }
        }

        /// Three or more ring bonds. CDK additionally excludes atoms on a fused
        /// bond; that refinement only matters for wedges drawn at such a nitrogen.
        func isBridgehead(_ id: Int) -> Bool {
            let ringNeighbors = neighbors[id, default: []].filter { ringBondKeys.contains(Self.key(id, $0)) }
            return ringNeighbors.count >= 3
        }

        /// Bonds that are not bridges, found with an iterative Tarjan low-link walk.
        private static func ringBonds(neighbors: [Int: [Int]], bonds: [Bond]) -> Set<Int64> {
            var order: [Int: Int] = [:]
            var low: [Int: Int] = [:]
            var bridges: Set<Int64> = []
            var counter = 0
            for start in neighbors.keys.sorted() where order[start] == nil {
                order[start] = counter
                low[start] = counter
                counter += 1
                var stack: [(node: Int, parent: Int?, next: Int)] = [(start, nil, 0)]
                while let top = stack.last {
                    let adjacent = neighbors[top.node, default: []]
                    if top.next < adjacent.count {
                        stack[stack.count - 1].next += 1
                        let next = adjacent[top.next]
                        if next == top.parent { continue }
                        if let seen = order[next] {
                            low[top.node] = min(low[top.node]!, seen)
                        } else {
                            order[next] = counter
                            low[next] = counter
                            counter += 1
                            stack.append((next, top.node, 0))
                        }
                    } else {
                        stack.removeLast()
                        if let parent = top.parent {
                            low[parent] = min(low[parent]!, low[top.node]!)
                            if low[top.node]! > order[parent]! { bridges.insert(key(parent, top.node)) }
                        }
                    }
                }
            }
            return Set(bonds.map { key($0.a1, $0.a2) }).subtracting(bridges)
        }
    }
}
