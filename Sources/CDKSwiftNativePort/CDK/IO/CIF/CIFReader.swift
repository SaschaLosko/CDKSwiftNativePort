import Foundation
#if canImport(CoreGraphics)
    import CoreGraphics
#endif

/// Reader for Crystallographic Information Files: small-molecule CIF, mmCIF coordinate files, and
/// mmCIF chemical components.
///
/// Each data block with atoms becomes one molecule. Chemical components carry their own bonds. For
/// coordinate files the bonds come from interatomic distances, with orders from the file's component
/// definitions, the standard residues, or the local geometry. A small-molecule structure is completed
/// by symmetry when the asymmetric unit holds only part of a molecule; an extended solid shows the
/// contents of its unit cell.
public enum CDKCIFReader {
    /// Symmetry completion stops here and the asymmetric unit is kept.
    private static let completionLimit = 2_000
    private static let unitCellLimit = 400

    public static func read(text: String) throws -> [Molecule] {
        let document = CIFDocument(text: text)
        guard !document.blocks.isEmpty else {
            throw ChemError.parseFailed("CIF file does not contain a data block.")
        }
        let molecules = document.blocks.compactMap(molecule(from:))
        guard !molecules.isEmpty else {
            throw ChemError.parseFailed("CIF file does not contain atom coordinates.")
        }
        return molecules
    }

    static func looksLikeCIF(_ text: String) -> Bool {
        for line in text.split(whereSeparator: \.isNewline).lazy.map({ $0.drop(while: \.isWhitespace) })
        where !line.isEmpty && !line.hasPrefix("#") && !line.hasPrefix("\u{FEFF}#") {
            return line.prefix(6).lowercased().hasSuffix("data_") || line.prefix(5).lowercased() == "data_"
        }
        return false
    }

    private static func molecule(from block: CIFDocument.Block) -> Molecule? {
        var molecule = coordinates(block) ?? component(block)
        guard var result = molecule, !result.atoms.isEmpty else { return nil }
        result.name = name(of: block)
        for (tag, label) in [
            ("_chemical_formula_sum", "Formula"), ("_chem_comp_formula", "Formula"),
            ("_symmetry_space_group_name_h-m", "Space Group"), ("_space_group_name_h-m_alt", "Space Group"),
            ("_cell_length_a", "Cell a"), ("_cell_length_b", "Cell b"), ("_cell_length_c", "Cell c"),
            ("_cell_angle_alpha", "Cell alpha"), ("_cell_angle_beta", "Cell beta"),
            ("_cell_angle_gamma", "Cell gamma"),
        ] {
            guard let value = block.item(tag), result.dataFields[label] == nil else { continue }
            result.dataFields[label] = [value]
            result.dataFieldOrder.append(label)
        }
        if let box = result.boundingBox(), result.atoms.count > 1, box.width <= 0.0001, box.height <= 0.0001 {
            result = Depiction2DGenerator.generate(for: result)
        }
        molecule = result
        return molecule
    }

    private static func name(of block: CIFDocument.Block) -> String {
        let name =
            block.item(
                "_chemical_name_common", "_chemical_name_systematic", "_chem_comp_name", "_struct_title")
            ?? block.name
        let line = name.split(whereSeparator: \.isWhitespace).joined(separator: " ")
        return line.isEmpty ? "CIF Molecule" : line
    }

    private static func element(_ raw: String) -> String? {
        let letters = raw.prefix { $0.isLetter }
        guard !letters.isEmpty else { return nil }
        for length in [2, 1] where letters.count >= length {
            let symbol = CDKDescriptorSupport.canonicalElementSymbol(String(letters.prefix(length)))
            if CIFBonding.isKnownElement(symbol) { return symbol }
        }
        return nil
    }

    /// An atom label such as `C12` or `CA1`: two letters name an element only where one alone does not
    /// already, since `CA` and `HO` are far more often a carbon and a hydrogen.
    private static func elementFromLabel(_ label: String) -> String? {
        let letters = label.drop { !$0.isLetter }.prefix { $0.isLetter }
        guard let first = letters.first else { return nil }
        let single = String(first).uppercased()
        if let second = letters.dropFirst().first, second.isLowercase || !CIFBonding.isKnownElement(single) {
            return element(String(letters))
        }
        return element(single) ?? element(String(letters))
    }

    private static func formalCharge(_ raw: String?) -> Int {
        guard let value = CIFDocument.number(raw), abs(value) <= 12 else { return 0 }
        return Int(value.rounded())
    }

    private static func makeAtom(
        id: Int, element: String, position: CIFVector?, charge: Int, label: String?
    ) -> Atom {
        let isDeuterium = element == "D"
        return Atom(
            id: id,
            externalID: label,
            element: isDeuterium ? "H" : element,
            position: CGPoint(x: position?.x ?? 0, y: position?.y ?? 0),
            zPosition: position?.z,
            charge: charge,
            isotopeMassNumber: isDeuterium ? 2 : nil)
    }
}

// MARK: - Coordinate files

extension CDKCIFReader {
    private struct CrystalAtom {
        var label: String
        var element: String
        var position: CIFVector
        var charge = 0
        var occupancy = 1.0
        var alternative = ""
        /// The atom's group is disordered about a special position, so its images overlap it.
        var overlapsItsImages = false
        var residue = ""
        var residueKey = ""
    }

    private static func coordinates(_ block: CIFDocument.Block) -> Molecule? {
        let cell = CIFUnitCell(block: block)
        var atoms: [CrystalAtom]
        let isMacromolecular: Bool
        if let table = block.table(category: "_atom_site_", requiring: "_atom_site_cartn_x") {
            isMacromolecular = table.tags.contains("_atom_site_label_atom_id")
            atoms = isMacromolecular ? macromolecularAtoms(table) : smallMoleculeAtoms(table, cell: cell)
        } else if let table = block.table(category: "_atom_site_", requiring: "_atom_site_fract_x"),
            let cell
        {
            isMacromolecular = false
            atoms = smallMoleculeAtoms(table, cell: cell)
        } else {
            return nil
        }
        guard !atoms.isEmpty else { return nil }

        if !isMacromolecular {
            atoms = withoutOverlaps(atoms)
            if let cell { atoms = completed(atoms, cell: cell, operations: operations(block)) }
        }
        return molecule(atoms, definitions: isMacromolecular ? componentBonds(block) : [:])
    }

    private static func smallMoleculeAtoms(_ table: CIFDocument.Loop, cell: CIFUnitCell?) -> [CrystalAtom] {
        let type = table.column("_atom_site_type_symbol")
        let label = table.column("_atom_site_label")
        let occupancy = table.column("_atom_site_occupancy")
        let assembly = table.column("_atom_site_disorder_assembly")
        let group = table.column("_atom_site_disorder_group")
        let calculated = table.column("_atom_site_calc_flag")
        let cartesian = ["x", "y", "z"].map { table.column("_atom_site_cartn_\($0)") }
        let fractional = ["x", "y", "z"].map { table.column("_atom_site_fract_\($0)") }

        /// The first group listed stands for each disorder assembly.
        var chosenGroups: [String: String] = [:]
        var atoms: [CrystalAtom] = []
        for row in 0..<table.rowCount {
            func vector(_ columns: [Int?]) -> CIFVector? {
                let values = columns.compactMap { CIFDocument.number(table.value(row, $0)) }
                return values.count == 3 ? CIFVector(x: values[0], y: values[1], z: values[2]) : nil
            }
            guard table.value(row, calculated) != "dum" else { continue }
            let name = table.value(row, label) ?? ""
            let symbol = table.value(row, type)
            guard let element = symbol.flatMap(element) ?? elementFromLabel(name),
                let position = vector(fractional).flatMap({ point in cell.map { $0.cartesian(point) } })
                    ?? vector(cartesian)
            else { continue }
            let groupName = table.value(row, group) ?? ""
            if !groupName.isEmpty {
                let key = table.value(row, assembly) ?? ""
                if let chosen = chosenGroups[key] {
                    guard chosen == groupName else { continue }
                } else {
                    chosenGroups[key] = groupName
                }
            }
            atoms.append(
                CrystalAtom(
                    label: name, element: element, position: position,
                    occupancy: CIFDocument.number(table.value(row, occupancy)) ?? 1,
                    overlapsItsImages: groupName.hasPrefix("-")))
        }
        return atoms
    }

    private static func macromolecularAtoms(_ table: CIFDocument.Loop) -> [CrystalAtom] {
        func column(_ name: String) -> Int? { table.column("_atom_site_\(name)") }
        let x = column("cartn_x")
        let y = column("cartn_y")
        let z = column("cartn_z")
        let type = column("type_symbol")
        let atomName = column("label_atom_id")
        let residueName = column("label_comp_id")
        let model = column("pdbx_pdb_model_num")
        let alternative = column("label_alt_id")
        let charge = column("pdbx_formal_charge")
        let residueColumns = [
            column("label_asym_id"), column("auth_asym_id"), column("label_seq_id"), column("auth_seq_id"),
            column("pdbx_pdb_ins_code"),
        ]

        let firstModel = table.rowCount > 0 ? table.value(0, model) : nil
        var chosenAlternative: [String: String] = [:]
        var atoms: [CrystalAtom] = []
        atoms.reserveCapacity(table.rowCount)
        for row in 0..<table.rowCount {
            guard table.value(row, model) == firstModel,
                let px = CIFDocument.number(table.value(row, x)),
                let py = CIFDocument.number(table.value(row, y)),
                let pz = CIFDocument.number(table.value(row, z))
            else { continue }
            let name = table.value(row, atomName) ?? ""
            guard let element = table.value(row, type).flatMap(element) ?? elementFromLabel(name) else { continue }
            let key = residueColumns.map { table.value(row, $0) ?? "" }.joined(separator: "|")
            if let label = table.value(row, alternative) {
                if let chosen = chosenAlternative[key] {
                    guard chosen == label else { continue }
                } else {
                    chosenAlternative[key] = label
                }
            }
            atoms.append(
                CrystalAtom(
                    label: name, element: element, position: CIFVector(x: px, y: py, z: pz),
                    charge: formalCharge(table.value(row, charge)),
                    residue: table.value(row, residueName) ?? "", residueKey: key))
        }
        return atoms
    }

    /// Sites closer than any bond are alternatives for one atom; the best occupied one stays.
    private static func withoutOverlaps(_ atoms: [CrystalAtom]) -> [CrystalAtom] {
        guard atoms.count <= completionLimit else { return atoms }
        var kept: [Int] = []
        for index in atoms.indices.sorted(by: { (-atoms[$0].occupancy, $0) < (-atoms[$1].occupancy, $1) })
        where kept.allSatisfy({ (atoms[$0].position - atoms[index].position).length > 0.5 }) {
            kept.append(index)
        }
        return kept.sorted().map { atoms[$0] }
    }

    private static func operations(_ block: CIFDocument.Block) -> [CIFSymmetryOperation] {
        for tag in ["_space_group_symop_operation_xyz", "_symmetry_equiv_pos_as_xyz"] {
            let category = tag.hasPrefix("_space") ? "_space_group_symop_" : "_symmetry_equiv_pos_"
            guard let table = block.table(category: category, requiring: tag) else { continue }
            let column = table.column(tag)
            let found = (0..<table.rowCount).compactMap { table.value($0, column).flatMap(CIFSymmetryOperation.init) }
            if !found.isEmpty { return found }
        }
        return []
    }

    /// Adds the symmetry images bonded to the asymmetric unit, until every molecule is whole.
    private static func completed(
        _ atoms: [CrystalAtom], cell: CIFUnitCell, operations: [CIFSymmetryOperation]
    ) -> [CrystalAtom] {
        let operations = operations.isEmpty ? [CIFSymmetryOperation("x,y,z")].compactMap { $0 } : operations
        let sources = atoms.filter { !$0.overlapsItsImages }.map { ($0, cell.fractional($0.position)) }
        // Every image of every source atom, before lattice translations.
        guard sources.count * operations.count <= 8_000 else { return atoms }
        let images = operations.flatMap { operation in sources.map { ($0.0, operation.apply($0.1)) } }

        // A point group has at most 48 operations, so a molecule holds at most that many images of an
        // atom; more means the bonds run through the crystal.
        let limit = min(completionLimit, max(atoms.count * 48, 200))
        var result = atoms
        var cursor = 0
        while cursor < result.count {
            let atom = result[cursor]
            cursor += 1
            if atom.overlapsItsImages { continue }
            let origin = cell.fractional(atom.position)
            for (source, image) in images {
                let reach = CIFBonding.reach(atom.element, source.element)
                guard reach > 0 else { continue }
                let nearest = origin - image
                let base = nearest.map { $0.rounded() }
                for shift in neighboringCells {
                    let position = cell.cartesian(image + base + shift)
                    let offset = position - atom.position
                    guard abs(offset.x) <= reach, abs(offset.y) <= reach, abs(offset.z) <= reach else { continue }
                    let distance = offset.length
                    guard distance > 0.5, distance <= reach else { continue }
                    if result.contains(where: { ($0.position - position).length < 0.5 }) { continue }
                    var added = source
                    added.position = position
                    result.append(added)
                    guard result.count <= limit else {
                        return unitCell(atoms, cell: cell, operations: operations) ?? atoms
                    }
                }
            }
        }
        return result
    }

    private static let neighboringCells: [CIFVector] = (-1...1).flatMap { x in
        (-1...1).flatMap { y in
            (-1...1).map { z in CIFVector(x: Double(x), y: Double(y), z: Double(z)) }
        }
    }

    /// The contents of one unit cell, for solids without separate molecules.
    private static func unitCell(
        _ atoms: [CrystalAtom], cell: CIFUnitCell, operations: [CIFSymmetryOperation]
    ) -> [CrystalAtom]? {
        guard atoms.count * operations.count <= unitCellLimit * 48 else { return nil }
        var result: [CrystalAtom] = []
        for operation in operations {
            for atom in atoms {
                let image = operation.apply(cell.fractional(atom.position))
                // Rounding keeps 0.99999 and 0 from landing on opposite faces.
                let wrapped = image.map { value in
                    let rounded = (value * 10_000).rounded() / 10_000
                    return rounded - rounded.rounded(.down)
                }
                var added = atom
                added.position = cell.cartesian(wrapped)
                if result.contains(where: { ($0.position - added.position).length < 0.5 }) { continue }
                result.append(added)
                if result.count > unitCellLimit { return nil }
            }
        }
        return result
    }

    private static func molecule(_ atoms: [CrystalAtom], definitions: [String: [Set<String>: BondOrder]]) -> Molecule {
        let pairs = CIFBonding.bonds(atoms.map { CIFBonding.Site(element: $0.element, position: $0.position) })
        var orders = [BondOrder](repeating: .single, count: pairs.count)
        var fixed: Set<Int> = []
        let names = CIFBondOrders.standardResidues
        for (index, atom) in atoms.enumerated()
        where definitions[atom.residue] != nil || names[atom.residue] != nil {
            fixed.insert(index)
        }
        for (index, pair) in pairs.enumerated() {
            let a = atoms[pair.0]
            let b = atoms[pair.1]
            guard a.residueKey == b.residueKey, !a.residue.isEmpty, a.residue == b.residue else { continue }
            if let definition = definitions[a.residue] {
                orders[index] = definition[[a.label, b.label]] ?? .single
            } else if names[a.residue]?.contains([a.label, b.label].sorted()) == true {
                orders[index] = .double
            }
        }
        let perceived = CIFBondOrders(
            elements: atoms.map { $0.element == "D" ? "H" : $0.element },
            positions: atoms.map(\.position),
            bonds: pairs,
            orders: orders,
            charges: atoms.map(\.charge),
            fixed: fixed,
            hydrogensPresent: atoms.contains { $0.element == "H" || $0.element == "D" })
        return Molecule(
            name: "",
            atoms: atoms.enumerated().map { index, atom in
                makeAtom(
                    id: index + 1, element: atom.element, position: atom.position,
                    charge: perceived.charges[index], label: atom.label)
            },
            bonds: pairs.enumerated().map { index, pair in
                Bond(id: index + 1, a1: pair.0 + 1, a2: pair.1 + 1, order: perceived.orders[index], stereo: .none)
            })
    }
}

// MARK: - Chemical components

extension CDKCIFReader {
    private static func component(_ block: CIFDocument.Block) -> Molecule? {
        guard let table = block.table(category: "_chem_comp_atom_", requiring: "_chem_comp_atom_atom_id") else {
            return nil
        }
        func column(_ names: String...) -> Int? {
            names.lazy.compactMap { table.column("_chem_comp_atom_\($0)") }.first
        }
        let identifier = column("atom_id")
        let type = column("type_symbol")
        let charge = column("charge", "pdbx_formal_charge")
        let aromatic = column("pdbx_aromatic_flag", "aromatic")
        func vectors(_ names: [String]) -> [CIFVector]? {
            let columns = names.map { table.column("_chem_comp_atom_\($0)") }
            guard columns.allSatisfy({ $0 != nil }) else { return nil }
            var result: [CIFVector] = []
            for row in 0..<table.rowCount {
                let values = columns.compactMap { CIFDocument.number(table.value(row, $0)) }
                guard values.count == 3 else { return nil }
                result.append(CIFVector(x: values[0], y: values[1], z: values[2]))
            }
            let first = result.first
            return result.count > 1 && result.allSatisfy { $0 == first } ? nil : result
        }
        let positions =
            vectors(["pdbx_model_cartn_x_ideal", "pdbx_model_cartn_y_ideal", "pdbx_model_cartn_z_ideal"])
            ?? vectors(["model_cartn_x", "model_cartn_y", "model_cartn_z"])
            ?? vectors(["x", "y", "z"])

        var idByName: [String: Int] = [:]
        var atoms: [Atom] = []
        for row in 0..<table.rowCount {
            guard let name = table.value(row, identifier) else { continue }
            let id = atoms.count + 1
            var atom = makeAtom(
                id: id, element: table.value(row, type).flatMap(element) ?? elementFromLabel(name) ?? "*",
                position: positions?[row],
                charge: formalCharge(table.value(row, charge)), label: name)
            atom.aromatic = isYes(table.value(row, aromatic))
            idByName[name] = id
            atoms.append(atom)
        }

        var bonds: [Bond] = []
        for (pair, order) in componentBondList(block).map({ ($0.atoms, $0.order) }) {
            guard let a = idByName[pair.0], let b = idByName[pair.1], a != b else { continue }
            bonds.append(Bond(id: bonds.count + 1, a1: a, a2: b, order: order, stereo: .none))
        }
        var molecule = Molecule(name: "", atoms: atoms, bonds: bonds)
        if bonds.contains(where: { $0.order == .aromatic }) {
            // Kekulé orders where they exist; otherwise the delocalized description stands.
            if let kekulized = try? CDKKekulization.kekulized(molecule) { molecule = kekulized }
        }
        guard positions == nil else { return molecule }
        return Depiction2DGenerator.generate(for: molecule)
    }

    private struct ComponentBond {
        let component: String
        let atoms: (String, String)
        let order: BondOrder
    }

    private static func componentBondList(_ block: CIFDocument.Block) -> [ComponentBond] {
        guard let table = block.table(category: "_chem_comp_bond_", requiring: "_chem_comp_bond_atom_id_1") else {
            return []
        }
        func column(_ names: String...) -> Int? {
            names.lazy.compactMap { table.column("_chem_comp_bond_\($0)") }.first
        }
        let component = column("comp_id")
        let first = column("atom_id_1")
        let second = column("atom_id_2")
        let order = column("value_order", "type")
        return (0..<table.rowCount).compactMap { row in
            guard let a = table.value(row, first), let b = table.value(row, second) else { return nil }
            return ComponentBond(
                component: table.value(row, component) ?? "", atoms: (a, b), order: bondOrder(table.value(row, order)))
        }
    }

    /// Bond orders by component and atom names, for coordinate files that define their components.
    private static func componentBonds(_ block: CIFDocument.Block) -> [String: [Set<String>: BondOrder]] {
        var result: [String: [Set<String>: BondOrder]] = [:]
        for bond in componentBondList(block) {
            result[bond.component, default: [:]][[bond.atoms.0, bond.atoms.1]] = bond.order
        }
        return result
    }

    private static func bondOrder(_ raw: String?) -> BondOrder {
        switch raw?.lowercased().prefix(4) {
        case "doub": return .double
        case "trip": return .triple
        case "arom", "delo": return .aromatic
        default: return .single
        }
    }

    private static func isYes(_ raw: String?) -> Bool {
        guard let first = raw?.lowercased().first else { return false }
        return first == "y"
    }
}
