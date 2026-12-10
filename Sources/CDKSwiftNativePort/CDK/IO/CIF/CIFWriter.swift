import Foundation

/// Writes molecules as mmCIF chemical components, the CIF form that records bonds and charges.
public enum CDKCIFWriter {
    public static func write(_ molecules: [Molecule]) throws -> String {
        guard !molecules.isEmpty else { throw ChemError.emptyInput }
        var lines: [String] = []
        for (index, molecule) in molecules.enumerated() {
            guard !molecule.atoms.isEmpty else {
                throw ChemError.parseFailed("Cannot write CIF for an empty molecule.")
            }
            // Chemical component identifiers hold up to five characters.
            let identifier = molecules.count == 1 ? "MOL" : "M\(String(index + 1, radix: 36).uppercased())"
            lines += component(molecule, identifier: identifier)
        }
        return lines.joined(separator: "\n") + "\n"
    }

    private static func component(_ molecule: Molecule, identifier: String) -> [String] {
        let name = molecule.name.split(whereSeparator: \.isWhitespace).joined(separator: " ")
        var lines = [
            "data_\(identifier)",
            "#",
            "_chem_comp.id    \(identifier)",
            "_chem_comp.name  \(quoted(name.isEmpty ? "Molecule" : name))",
            "_chem_comp.type  non-polymer",
            "#",
            "loop_",
            "_chem_comp_atom.comp_id",
            "_chem_comp_atom.atom_id",
            "_chem_comp_atom.type_symbol",
            "_chem_comp_atom.charge",
            "_chem_comp_atom.pdbx_aromatic_flag",
            "_chem_comp_atom.model_Cartn_x",
            "_chem_comp_atom.model_Cartn_y",
            "_chem_comp_atom.model_Cartn_z",
            "_chem_comp_atom.pdbx_ordinal",
        ]

        var counts: [String: Int] = [:]
        var names: [Int: String] = [:]
        for (index, atom) in molecule.atoms.enumerated() {
            let raw = CDKDescriptorSupport.canonicalElementSymbol(atom.element)
            let element = raw == "H" && atom.isotopeMassNumber == 2 ? "D" : CIFBonding.isKnownElement(raw) ? raw : "X"
            counts[element, default: 0] += 1
            let atomName = "\(element.uppercased())\(counts[element] ?? 1)"
            names[atom.id] = atomName
            lines.append(
                [
                    identifier, atomName, element.uppercased(), String(atom.charge), atom.aromatic ? "Y" : "N",
                    coordinate(Double(atom.position.x)), coordinate(Double(atom.position.y)),
                    coordinate(atom.zPosition ?? 0), String(index + 1),
                ].joined(separator: " "))
        }

        let bonds = molecule.bonds.compactMap { bond -> String? in
            guard let a = names[bond.a1], let b = names[bond.a2] else { return nil }
            return "\(identifier) \(a) \(b) \(order(bond.order)) \(bond.order == .aromatic ? "Y" : "N")"
        }
        if !bonds.isEmpty {
            lines += [
                "#",
                "loop_",
                "_chem_comp_bond.comp_id",
                "_chem_comp_bond.atom_id_1",
                "_chem_comp_bond.atom_id_2",
                "_chem_comp_bond.value_order",
                "_chem_comp_bond.pdbx_aromatic_flag",
            ]
            lines += bonds
        }
        lines.append("#")
        return lines
    }

    private static func order(_ order: BondOrder) -> String {
        switch order {
        case .single: return "SING"
        case .double: return "DOUB"
        case .triple: return "TRIP"
        case .aromatic: return "AROM"
        }
    }

    private static func coordinate(_ value: Double) -> String {
        String(format: "%.4f", locale: Locale(identifier: "en_US_POSIX"), value)
    }

    /// Quotes a one-line value; a quote character ends a value only where a blank follows it.
    private static func quoted(_ value: String) -> String {
        let ascii = value.unicodeScalars.allSatisfy { $0.isASCII && $0.value >= 32 }
        if ascii, !value.contains("' "), !value.hasSuffix("'") { return "'\(value)'" }
        if ascii, !value.contains("\" "), !value.hasSuffix("\"") { return "\"\(value)\"" }
        return "\n;\(value)\n;"
    }
}
