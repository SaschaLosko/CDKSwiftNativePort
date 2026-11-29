import Foundation

#if canImport(CoreGraphics)
    import CoreGraphics
#endif

enum CDKGeometricBondLayout {
    static func applying(to molecule: Molecule) -> Molecule {
        let geometricBonds = molecule.bonds.filter { $0.order == .double && $0.doubleBondStereo != nil }
        guard !geometricBonds.isEmpty else { return molecule }

        let graph = CDKMolecularGraph(molecule: molecule)
        let directionCenters = directionCenters(in: molecule)
        let fixedStereoCenters = Set(
            molecule.bonds.compactMap { bond -> Int? in
                guard bond.order == .single, !isDirectionMarker(bond, centers: directionCenters) else { return nil }
                switch bond.stereo {
                case .up, .down: return bond.a1
                case .upReversed, .downReversed: return bond.a2
                case .none, .either: return nil
                }
            })
        var positions = Dictionary(uniqueKeysWithValues: molecule.atoms.map { ($0.id, $0.position) })

        for bond in geometricBonds {
            guard let configuration = bond.doubleBondStereo,
                let refs = bond.stereoReferenceAtomIDs, refs.count == 4,
                CDKEdgeKey(refs[1], refs[2]) == CDKEdgeKey(bond.a1, bond.a2),
                let first = positions[refs[0]], let start = positions[refs[1]],
                let end = positions[refs[2]], let last = positions[refs[3]]
            else { continue }

            let dx = end.x - start.x
            let dy = end.y - start.y
            let lengthSquared = dx * dx + dy * dy
            let firstSide = dx * (first.y - start.y) - dy * (first.x - start.x)
            let lastSide = dx * (last.y - start.y) - dy * (last.x - start.x)
            guard lengthSquared > 1e-10, abs(firstSide) > 1e-8, abs(lastSide) > 1e-8,
                (firstSide * lastSide > 0) != (configuration == .cis),
                let left = fragment(graph: graph, from: refs[1], excluding: refs[2]),
                let right = fragment(graph: graph, from: refs[2], excluding: refs[1])
            else { continue }

            // Reflect one connected fragment across the double bond. A ring has
            // no separable fragment. Preserve any previously assigned wedges.
            let candidates = left.count <= right.count ? [left, right] : [right, left]
            guard let movable = candidates.first(where: { $0.isDisjoint(with: fixedStereoCenters) }) else {
                continue
            }
            for id in movable {
                guard let point = positions[id] else { continue }
                let fraction = ((point.x - start.x) * dx + (point.y - start.y) * dy) / lengthSquared
                positions[id] = CGPoint(
                    x: 2 * (start.x + dx * fraction) - point.x,
                    y: 2 * (start.y + dy * fraction) - point.y)
            }
        }

        reflectRingSegments(
            for: geometricBonds, graph: graph, fixedStereoCenters: fixedStereoCenters, positions: &positions)

        var result = molecule
        for index in result.atoms.indices {
            if let position = positions[result.atoms[index].id] {
                result.atoms[index].position = position
            }
        }
        return result
    }

    /// The double bonds whose drawn configuration differs from the stored one,
    /// or is not unambiguous: every substituent must be clearly off the bond
    /// axis, and two substituents on one atom must lie on opposite sides, as
    /// CDK and InChI read drawings.
    private static func unsatisfied(
        _ bonds: [Bond], graph: CDKMolecularGraph, positions: [Int: CGPoint]
    ) -> [Int] {
        bonds.compactMap { bond in
            guard let configuration = bond.doubleBondStereo, let refs = bond.stereoReferenceAtomIDs,
                refs.count == 4, let first = positions[refs[0]], let start = positions[refs[1]],
                let end = positions[refs[2]], let last = positions[refs[3]]
            else { return nil }
            let dx = end.x - start.x
            let dy = end.y - start.y
            func side(_ point: CGPoint) -> CGFloat { dx * (point.y - start.y) - dy * (point.x - start.x) }
            let length = hypot(dx, dy)
            let firstSide = side(first)
            let lastSide = side(last)
            guard length > 1e-6, abs(firstSide) > 0.1 * length * length, abs(lastSide) > 0.1 * length * length
            else { return bond.id }
            for (atom, other, reference) in [(refs[1], refs[2], refs[0]), (refs[2], refs[1], refs[3])] {
                for neighbor in graph.neighbors(of: atom) where neighbor != other && neighbor != reference {
                    guard let point = positions[neighbor], let referencePoint = positions[reference] else { continue }
                    if side(point) * side(referencePoint) >= 0 { return bond.id }
                }
            }
            return (firstSide * lastSide > 0) == (configuration == .cis) ? nil : bond.id
        }
    }

    /// A ring alkene cannot be fixed by reflecting a fragment across the bond.
    /// Instead fold the ring system: for two atoms whose removal separates part
    /// of it, reflect that part across the line through them. Every bond keeps
    /// its length, because the moved part touches the rest only at the two
    /// hinge atoms on the mirror line. Java CDK places such macrocycles from
    /// templates; folding reaches the same configurations without a template
    /// library. A fold is kept only when it fixes configurations without
    /// breaking others or crowding atoms.
    private static func reflectRingSegments(
        for bonds: [Bond], graph: CDKMolecularGraph, fixedStereoCenters: Set<Int>,
        positions: inout [Int: CGPoint]
    ) {
        var remaining = unsatisfied(bonds, graph: graph, positions: positions)
        guard !remaining.isEmpty else { return }
        let atomIDs = graph.atomIDs
        guard atomIDs.count <= 400 else { return }
        let bondLength = medianBondLength(graph: graph, positions: positions) ?? 1.5
        let crowding = 0.4 * bondLength

        var improved = true
        while improved && !remaining.isEmpty {
            improved = false
            var best: (moved: Set<Int>, positions: [Int: CGPoint], left: Int)?
            pairs: for (index, hinge) in atomIDs.enumerated() where graph.neighbors(of: hinge).count >= 2 {
                for other in atomIDs[(index + 1)...] where graph.neighbors(of: other).count >= 2 {
                    guard let p = positions[hinge], let q = positions[other],
                        hypot(q.x - p.x, q.y - p.y) > 1e-6,
                        !fixedStereoCenters.contains(hinge), !fixedStereoCenters.contains(other)
                    else { continue }
                    for part in components(graph: graph, removing: [hinge, other])
                    where part.count < atomIDs.count - 2 && part.isDisjoint(with: fixedStereoCenters) {
                        var candidate = positions
                        reflect(part, across: p, q, positions: &candidate)
                        let left = unsatisfied(bonds, graph: graph, positions: candidate)
                        guard left.count < remaining.count, Set(left).isSubset(of: Set(remaining)),
                            !crowded(part, positions: candidate, minimum: crowding)
                        else { continue }
                        if best == nil || left.count < best!.left || part.count < best!.moved.count {
                            best = (part, candidate, left.count)
                        }
                        if left.isEmpty && part.count <= 3 { break pairs }
                    }
                }
            }
            // A squeezed ring can leave both substituents of an alkene carbon
            // on one side of the bond. Placing that carbon at the centroid of
            // its three neighbors gives it a trigonal geometry; keep the move
            // only with reasonable bond lengths.
            if best == nil {
                let ends = Set(
                    bonds.filter { remaining.contains($0.id) }.flatMap { [$0.a1, $0.a2] })
                for atom in ends.sorted() where !fixedStereoCenters.contains(atom) {
                    let neighbors = graph.neighbors(of: atom)
                    guard neighbors.count == 3 else { continue }
                    let points = neighbors.compactMap { positions[$0] }
                    guard points.count == 3 else { continue }
                    // The centroid lies inside the neighbors' triangle, so they
                    // surround the atom. (The one point at equal bond lengths is
                    // usually the squeezed position itself.)
                    let centroid = CGPoint(
                        x: points.map(\.x).reduce(0, +) / 3, y: points.map(\.y).reduce(0, +) / 3)
                    guard
                        points.allSatisfy({ point in
                            let distance = hypot(point.x - centroid.x, point.y - centroid.y)
                            return distance > 0.45 * bondLength && distance < 1.6 * bondLength
                        })
                    else { continue }
                    var candidate = positions
                    candidate[atom] = centroid
                    let left = unsatisfied(bonds, graph: graph, positions: candidate)
                    guard left.count < remaining.count, Set(left).isSubset(of: Set(remaining)),
                        !crowded([atom], positions: candidate, minimum: crowding)
                    else { continue }
                    best = ([atom], candidate, left.count)
                    break
                }
            }
            if let best {
                positions = best.positions
                remaining = unsatisfied(bonds, graph: graph, positions: positions)
                improved = true
            }
        }
    }

    private static func components(graph: CDKMolecularGraph, removing removed: Set<Int>) -> [Set<Int>] {
        var seen = removed
        var parts: [Set<Int>] = []
        for start in graph.atomIDs where !seen.contains(start) {
            var part: Set<Int> = [start]
            var pending = [start]
            seen.insert(start)
            while let atom = pending.popLast() {
                for neighbor in graph.neighbors(of: atom) where !seen.contains(neighbor) {
                    seen.insert(neighbor)
                    part.insert(neighbor)
                    pending.append(neighbor)
                }
            }
            parts.append(part)
        }
        return parts
    }

    private static func reflect(_ ids: Set<Int>, across p: CGPoint, _ q: CGPoint, positions: inout [Int: CGPoint]) {
        let dx = q.x - p.x
        let dy = q.y - p.y
        let lengthSquared = dx * dx + dy * dy
        for id in ids {
            guard let point = positions[id] else { continue }
            let fraction = ((point.x - p.x) * dx + (point.y - p.y) * dy) / lengthSquared
            positions[id] = CGPoint(x: 2 * (p.x + dx * fraction) - point.x, y: 2 * (p.y + dy * fraction) - point.y)
        }
    }

    private static func crowded(_ moved: Set<Int>, positions: [Int: CGPoint], minimum: CGFloat) -> Bool {
        for id in moved {
            guard let a = positions[id] else { continue }
            for (other, b) in positions where !moved.contains(other) {
                if hypot(a.x - b.x, a.y - b.y) < minimum { return true }
            }
        }
        return false
    }

    private static func medianBondLength(graph: CDKMolecularGraph, positions: [Int: CGPoint]) -> CGFloat? {
        let lengths = graph.edgeBonds.keys.compactMap { edge -> CGFloat? in
            guard let a = positions[edge.a], let b = positions[edge.b] else { return nil }
            return hypot(a.x - b.x, a.y - b.y)
        }.sorted()
        return lengths.isEmpty ? nil : lengths[lengths.count / 2]
    }

    /// The SMILES parser stores slash directions as single-bond stereo markers
    /// and records their shared configuration on the double bond.
    static func directionCenters(in molecule: Molecule) -> Set<Int> {
        Set(
            molecule.bonds.lazy.filter { $0.order == .double && $0.stereo == .either && $0.doubleBondStereo != nil }
                .flatMap { [$0.a1, $0.a2] })
    }

    static func isDirectionMarker(_ bond: Bond, centers: Set<Int>) -> Bool {
        guard bond.order == .single, centers.contains(bond.a1) || centers.contains(bond.a2) else { return false }
        return bond.stereo == .up || bond.stereo == .down
    }

    private static func fragment(graph: CDKMolecularGraph, from start: Int, excluding other: Int) -> Set<Int>? {
        let cut = CDKEdgeKey(start, other)
        var visited: Set<Int> = [start]
        var pending = [start]
        while let atom = pending.popLast() {
            for neighbor in graph.neighbors(of: atom) where CDKEdgeKey(atom, neighbor) != cut {
                guard neighbor != other else { return nil }
                if visited.insert(neighbor).inserted { pending.append(neighbor) }
            }
        }
        return visited
    }
}
