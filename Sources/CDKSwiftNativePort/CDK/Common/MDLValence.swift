import Foundation

/// The MDL valence model of CDK's `MDLValence` (2.14.1): the implicit hydrogen
/// count of an atom from its element, charge and explicit valence.
enum CDKMDLValence {
    /// Allowed valences by element and formal charge, in increasing order.
    private static let valences: [String: [Int: [Int]]] = [
        "H": [0: [1]],
        "Li": [0: [1]],
        "Be": [0: [2], 1: [1]],
        "B": [-4: [1], -3: [2], -2: [3, 5], -1: [4], 0: [3], 1: [2], 2: [1]],
        "C": [-3: [1], -2: [2], -1: [3, 5], 0: [4], 1: [3], 2: [2], 3: [1]],
        "N": [-2: [1], -1: [2], 0: [3, 5], 1: [4], 2: [3], 3: [2], 4: [1]],
        "O": [-1: [1], 0: [2], 1: [3, 5], 2: [4], 3: [3], 4: [2], 5: [1]],
        "F": [0: [1], 1: [2], 2: [3, 5], 3: [4], 4: [3], 5: [2], 6: [1]],
        "Na": [0: [1]],
        "Mg": [0: [2], 1: [1]],
        "Al": [-4: [1, 3, 5, 7], -3: [2, 4, 6], -2: [3, 5], -1: [4], 0: [3], 1: [2], 2: [1]],
        "Si": [-3: [1, 3, 5, 7], -2: [2, 4, 6], -1: [3, 5], 0: [4], 1: [3], 2: [2], 3: [1]],
        "P": [-2: [1, 3, 5, 7], -1: [2, 4, 6], 0: [3, 5], 1: [4], 2: [3], 3: [2], 4: [1]],
        "S": [-1: [1, 3, 5, 7], 0: [2, 4, 6], 1: [3, 5], 2: [4], 3: [3], 4: [2], 5: [1]],
        "Cl": [0: [1, 3, 5, 7], 1: [2, 4, 6], 2: [3, 5], 3: [4], 4: [3], 5: [2], 6: [1]],
        "K": [0: [1]],
        "Ca": [0: [2], 1: [1]],
        "Ga": [-4: [1, 3, 5, 7], -3: [2, 4, 6], -2: [3, 5], -1: [4], 0: [3], 2: [1]],
        "Ge": [-3: [1, 3, 5, 7], -2: [2, 4, 6], -1: [3, 5], 0: [4], 1: [3], 3: [1]],
        "As": [-2: [1, 3, 5, 7], -1: [2, 4, 6], 0: [3, 5], 1: [4], 2: [3], 4: [1]],
        "Se": [-1: [1, 3, 5, 7], 0: [2, 4, 6], 1: [3, 5], 2: [4], 3: [3], 5: [1]],
        "Br": [0: [1, 3, 5, 7], 1: [2, 4, 6], 2: [3, 5], 3: [4], 4: [3], 6: [1]],
        "Rb": [0: [1]],
        "Sr": [0: [2], 1: [1]],
        "In": [-4: [1, 3, 5, 7], -3: [2, 4, 6], -2: [3, 5], -1: [2, 4], 0: [3], 2: [1]],
        "Sn": [-3: [1, 3, 5, 7], -2: [2, 4, 6], -1: [3, 5], 0: [2, 4], 1: [3], 3: [1]],
        "Sb": [-2: [1, 3, 5, 7], -1: [2, 4, 6], 0: [3, 5], 1: [2, 4], 2: [3], 4: [1]],
        "Te": [-1: [1, 3, 5, 7], 0: [2, 4, 6], 1: [3, 5], 2: [2, 4], 3: [3], 5: [1]],
        "I": [0: [1, 3, 5, 7], 1: [2, 4, 6], 2: [3, 5], 3: [2, 4], 4: [3], 6: [1]],
        "Cs": [0: [1]],
        "Ba": [0: [2], 1: [1]],
        "Tl": [-4: [1, 3, 5, 7], -3: [2, 4, 6], -2: [3, 5], -1: [2, 4], 0: [1, 3]],
        "Pb": [-3: [1, 3, 5, 7], -2: [2, 4, 6], -1: [3, 5], 0: [2, 4], 1: [3], 3: [1]],
        "Bi": [-2: [1, 3, 5, 7], -1: [2, 4, 6], 0: [3, 5], 1: [2, 4], 2: [3], 4: [1]],
        "Po": [-1: [1, 3, 5, 7], 0: [2, 4, 6], 1: [3, 5], 2: [2, 4], 3: [3], 5: [1]],
        "At": [0: [1, 3, 5, 7], 1: [2, 4, 6], 2: [3, 5], 3: [2, 4], 4: [3], 6: [1]],
        "Fr": [0: [1]],
        "Ra": [0: [2], 1: [1]],
    ]

    /// Implicit hydrogens for an atom whose bonds contribute `explicitValence`.
    /// Elements and charges outside the model have none.
    static func implicitHydrogens(element: String, charge: Int, explicitValence: Int) -> Int {
        guard let allowed = valences[CDKDescriptorSupport.canonicalElementSymbol(element)]?[charge],
            let valence = allowed.first(where: { explicitValence <= $0 })
        else { return 0 }
        return valence - explicitValence
    }

    /// Implicit hydrogens of `atom` with the given bonds. An aromatic bond
    /// counts 1.5 and the sum is rounded up, so a ring carbon with two aromatic
    /// bonds has one. Unpaired electrons (MDL `RAD`: 2 is a doublet, 1 and 3
    /// carry two) take valence as bonds do.
    static func implicitHydrogens(for atom: Atom, bonds: [Bond]) -> Int {
        let bondValence = bonds.reduce(0.0) {
            $0 + ($1.coordinateBondReferenceAtomID == nil ? $1.order.valenceContribution : 0)
        }
        let unpaired = atom.radical.map { $0 == 2 ? 1 : 2 } ?? 0
        return implicitHydrogens(
            element: atom.element, charge: atom.charge,
            explicitValence: Int(bondValence.rounded(.up)) + unpaired)
    }
}
