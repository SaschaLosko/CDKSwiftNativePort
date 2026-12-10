import XCTest

@testable import CDKSwiftNativePort

final class CIFReaderTests: XCTestCase {
    private func key(_ molecule: Molecule) -> String {
        CDKMoleculeIdentifierService.compute(for: molecule).inchiKey
    }

    private func counts(_ molecule: Molecule) -> [String: Int] {
        Dictionary(molecule.atoms.map { ($0.element, 1) }, uniquingKeysWith: +)
    }

    private func doubleBonds(_ molecule: Molecule) -> Int {
        molecule.bonds.filter { $0.order == .double }.count
    }

    // MARK: - Syntax

    func testTokenizerReadsQuotedValuesTextFieldsAndLoops() {
        let document = CIFDocument(
            text: """
                # a comment
                data_demo
                _chemical_name_common 'it''s 5'-end'
                _cell_length_a 5.565(1)   # trailing comment
                _cell.length_b "two words"
                _text
                ;first line
                second line
                ;
                loop_
                _atom_site_label
                _atom_site_fract_x
                C1 0.25 'O 1' ?
                H1 .
                data_second
                _x 1
                """)

        XCTAssertEqual(document.blocks.map(\.name), ["demo", "second"])
        let block = document.blocks[0]
        XCTAssertEqual(block.items["_chemical_name_common"], "it''s 5'-end")
        XCTAssertEqual(CIFDocument.number(block.items["_cell_length_a"]), 5.565)
        XCTAssertEqual(block.items["_cell_length_b"], "two words")
        XCTAssertEqual(block.items["_text"], "first line\nsecond line")
        XCTAssertEqual(block.loops.count, 1)
        XCTAssertEqual(block.loops[0].rowCount, 3)
        XCTAssertEqual(block.loops[0].value(1, 0), "O 1")
        XCTAssertNil(block.loops[0].value(1, 1))
        XCTAssertNil(block.loops[0].value(2, 1))
    }

    func testSymmetryOperationsParseFractionsAndSigns() throws {
        let operation = try XCTUnwrap(CIFSymmetryOperation("-y+1/2, x-y, 1/4+z"))
        let image = operation.apply(CIFVector(x: 0.1, y: 0.2, z: 0.3))
        XCTAssertEqual(image.x, 0.3, accuracy: 1e-9)
        XCTAssertEqual(image.y, -0.1, accuracy: 1e-9)
        XCTAssertEqual(image.z, 0.55, accuracy: 1e-9)
        XCTAssertNil(CIFSymmetryOperation("x,y"))
        XCTAssertNil(CIFSymmetryOperation("x,y,q"))
    }

    func testUnitCellConvertsBothWays() throws {
        let document = CIFDocument(
            text: """
                data_cell
                _cell_length_a 7.1
                _cell_length_b 8.2
                _cell_length_c 9.3
                _cell_angle_alpha 81
                _cell_angle_beta 102.5
                _cell_angle_gamma 113
                """)
        let cell = try XCTUnwrap(CIFUnitCell(block: document.blocks[0]))
        XCTAssertEqual(cell.cartesian(CIFVector(x: 1, y: 0, z: 0)).length, 7.1, accuracy: 1e-9)
        XCTAssertEqual(cell.cartesian(CIFVector(x: 0, y: 1, z: 0)).length, 8.2, accuracy: 1e-9)
        XCTAssertEqual(cell.cartesian(CIFVector(x: 0, y: 0, z: 1)).length, 9.3, accuracy: 1e-9)
        let point = CIFVector(x: 0.31, y: -0.42, z: 0.77)
        let back = cell.fractional(cell.cartesian(point))
        XCTAssertEqual(back.x, point.x, accuracy: 1e-9)
        XCTAssertEqual(back.y, point.y, accuracy: 1e-9)
        XCTAssertEqual(back.z, point.z, accuracy: 1e-9)
    }

    // MARK: - Small molecules

    /// Urea lies on a mirror site: the asymmetric unit holds one nitrogen and two hydrogens.
    static let urea = """
        data_urea
        _chemical_name_common urea
        _chemical_formula_sum 'C H4 N2 O'
        _symmetry_space_group_name_H-M 'P -4 21 m'
        _cell_length_a 5.565(1)
        _cell_length_b 5.565(1)
        _cell_length_c 4.684(1)
        _cell_angle_alpha 90
        _cell_angle_beta 90
        _cell_angle_gamma 90
        loop_
        _symmetry_equiv_pos_as_xyz
        'x, y, z'
        '-x, -y, z'
        'y, -x, -z'
        '-y, x, -z'
        '-x+1/2, y+1/2, -z'
        'x+1/2, -y+1/2, -z'
        '-y+1/2, -x+1/2, z'
        'y+1/2, x+1/2, z'
        loop_
        _atom_site_label
        _atom_site_type_symbol
        _atom_site_fract_x
        _atom_site_fract_y
        _atom_site_fract_z
        _atom_site_occupancy
        C1 C 0.0000 0.5000 0.3260(3) 1
        O1 O 0.0000 0.5000 0.5953(4) 1
        N1 N 0.1459(2) 0.6459(2) 0.1766(3) 1
        H1 H 0.2575 0.7575 0.2827 1
        H2 H 0.1441 0.6441 -0.0380 1
        """

    func testCompletesAMoleculeOnASpecialPosition() throws {
        let molecules = try CDKCIFReader.read(text: Self.urea)
        XCTAssertEqual(molecules.count, 1)
        let urea = molecules[0]
        XCTAssertEqual(urea.name, "urea")
        XCTAssertEqual(counts(urea), ["C": 1, "O": 1, "N": 2, "H": 4])
        XCTAssertEqual(urea.bondCount, 7)
        XCTAssertEqual(doubleBonds(urea), 1)
        XCTAssertTrue(urea.atoms.allSatisfy { $0.charge == 0 && $0.zPosition != nil })
        XCTAssertEqual(key(urea), "XSQUKJJJFZCRTK-UHFFFAOYSA-N")
        XCTAssertEqual(urea.dataFields["Space Group"], ["P -4 21 m"])
        XCTAssertEqual(urea.dataFields["Formula"], ["C H4 N2 O"])
    }

    /// Half a benzene molecule about an inversion centre, in Cartesian-like fractions of a 10 Å cell.
    func testAssignsAromaticDoubleBondsFromGeometry() throws {
        var rows: [String] = []
        for index in 0..<3 {
            let angle = Double(index) * .pi / 3
            rows.append(String(format: "C%d C %.5f %.5f 0", index + 1, 0.1395 * cos(angle), 0.1395 * sin(angle)))
            rows.append(String(format: "H%d H %.5f %.5f 0", index + 1, 0.2480 * cos(angle), 0.2480 * sin(angle)))
        }
        let text = """
            data_benzene
            _cell_length_a 10
            _cell_length_b 10
            _cell_length_c 10
            _cell_angle_alpha 90
            _cell_angle_beta 90
            _cell_angle_gamma 90
            loop_
            _space_group_symop_operation_xyz
            x,y,z
            -x,-y,-z
            loop_
            _atom_site_label
            _atom_site_type_symbol
            _atom_site_fract_x
            _atom_site_fract_y
            _atom_site_fract_z
            \(rows.joined(separator: "\n"))
            """
        let benzene = try XCTUnwrap(CDKCIFReader.read(text: text).first)
        XCTAssertEqual(counts(benzene), ["C": 6, "H": 6])
        XCTAssertEqual(benzene.bondCount, 12)
        XCTAssertEqual(doubleBonds(benzene), 3)
        XCTAssertEqual(key(benzene), "UHOVQNZJYSORNB-UHFFFAOYSA-N")
    }

    /// A coordinate-only structure in ångströms, without a cell.
    private func structure(_ atoms: [(String, Double, Double, Double)]) throws -> Molecule {
        let rows = atoms.enumerated().map { index, atom in
            String(format: "%@%d %@ %.4f %.4f %.4f", atom.0, index + 1, atom.0, atom.1, atom.2, atom.3)
        }
        let text = """
            data_structure
            loop_
            _atom_site_label
            _atom_site_type_symbol
            _atom_site_Cartn_x
            _atom_site_Cartn_y
            _atom_site_Cartn_z
            \(rows.joined(separator: "\n"))
            """
        return try XCTUnwrap(CDKCIFReader.read(text: text).first)
    }

    private func ring(_ elements: [String], radius: Double = 1.395) -> [(String, Double, Double, Double)] {
        elements.enumerated().map { index, element in
            let angle = Double(index) * .pi / 3
            return (element, radius * cos(angle), radius * sin(angle), 0)
        }
    }

    private func reference(_ smiles: String) throws -> String {
        key(try XCTUnwrap(CDKSMILESReader.read(text: smiles).first))
    }

    func testPerceivesBondOrdersAndChargesFromGeometry() throws {
        // Phenolate: the short C-O bond stays single and the oxygen carries the charge.
        var phenolate = ring(["C", "C", "C", "C", "C", "C"])
        phenolate.append(("O", 1.395 + 1.31, 0, 0))
        phenolate += ring(["H", "H", "H", "H", "H", "H"], radius: 2.48).dropFirst()
        let phenolateMolecule = try structure(phenolate)
        XCTAssertEqual(doubleBonds(phenolateMolecule), 3)
        XCTAssertEqual(phenolateMolecule.atoms.filter { $0.element == "O" }.map(\.charge), [-1])
        XCTAssertEqual(key(phenolateMolecule), try reference("[O-]C1=CC=CC=C1"))

        // Pyridine: the two-coordinate nitrogen takes a ring double bond and stays neutral.
        let pyridine = try structure(
            ring(["N", "C", "C", "C", "C", "C"]) + ring(["H", "H", "H", "H", "H", "H"], radius: 2.48).dropFirst())
        XCTAssertEqual(doubleBonds(pyridine), 3)
        XCTAssertTrue(pyridine.atoms.allSatisfy { $0.charge == 0 })
        XCTAssertEqual(key(pyridine), try reference("C1=CC=NC=C1"))

        // Pyridinium: the same ring with a hydrogen on nitrogen.
        let pyridinium = try structure(
            ring(["N", "C", "C", "C", "C", "C"]) + ring(["H", "H", "H", "H", "H", "H"], radius: 2.45))
        XCTAssertEqual(doubleBonds(pyridinium), 3)
        XCTAssertEqual(pyridinium.atoms[0].charge, 1)
        XCTAssertEqual(key(pyridinium), try reference("C1=CC=[NH+]C=C1"))

        // An amide without located hydrogens keeps its carbonyl.
        let acetamide = try structure([
            ("C", 0, 0, 0), ("O", 0, 1.23, 0), ("N", 1.15, -0.67, 0), ("C", -1.31, -0.75, 0),
        ])
        XCTAssertEqual(acetamide.bonds.filter { $0.order == .double }.map { [$0.a1, $0.a2].sorted() }, [[1, 2]])
        XCTAssertTrue(acetamide.atoms.allSatisfy { $0.charge == 0 })

        // Nitromethane is written with separated charges.
        let nitromethane = try structure([
            ("N", 0, 0, 0), ("O", 1.06, 0.61, 0), ("O", -1.06, 0.61, 0), ("C", 0, -1.47, 0),
            ("H", 1.03, -1.83, 0), ("H", -0.51, -1.83, 0.89), ("H", -0.51, -1.83, -0.89),
        ])
        XCTAssertEqual(key(nitromethane), try reference("C[N+](=O)[O-]"))

        // Acetonitrile: a linear carbon and a short bond make the triple bond.
        let acetonitrile = try structure([
            ("C", 0, 0, 0), ("C", 1.46, 0, 0), ("N", 2.62, 0, 0),
            ("H", -0.36, 1.03, 0), ("H", -0.36, -0.51, 0.89), ("H", -0.36, -0.51, -0.89),
        ])
        XCTAssertEqual(acetonitrile.bonds.filter { $0.order == .triple }.count, 1)
        XCTAssertEqual(key(acetonitrile), try reference("CC#N"))

        // Acetate: one carbonyl, one charged oxygen.
        let acetate = try structure([
            ("C", 0, 0, 0), ("O", 1.09, 0.63, 0), ("O", -1.09, 0.63, 0), ("C", 0, -1.51, 0),
            ("H", 1.03, -1.87, 0), ("H", -0.51, -1.87, 0.89), ("H", -0.51, -1.87, -0.89),
        ])
        XCTAssertEqual(key(acetate), try reference("CC(=O)[O-]"))

        // Dimethyl sulfone and the sulfate of a sulfonic acid keep their S=O bonds.
        let sulfone = try structure([
            ("S", 0, 0, 0), ("O", 0, 1.18, 0.83), ("O", 0, -1.18, 0.83), ("C", 1.45, 0, -1.03),
            ("C", -1.45, 0, -1.03),
        ])
        XCTAssertEqual(doubleBonds(sulfone), 2)

        // A copper phenolate: the bond to the metal stands for the charge.
        var copper = phenolate
        copper.append(("Cu", 1.395 + 1.31 + 1.90, 0, 0))
        let complex = try structure(copper)
        XCTAssertEqual(doubleBonds(complex), 3)
        XCTAssertTrue(complex.atoms.allSatisfy { $0.charge == 0 })
        XCTAssertNotNil(complex.bond(between: 7, and: complex.atoms.count))
    }

    func testKeepsOneDisorderGroupAndReadsElementsFromLabels() throws {
        let text = """
            data_disorder
            _cell_length_a 12
            _cell_length_b 12
            _cell_length_c 12
            loop_
            _atom_site_label
            _atom_site_Cartn_x
            _atom_site_Cartn_y
            _atom_site_Cartn_z
            _atom_site_disorder_group
            C1 0 0 0 .
            Cl1A 1.77 0 0 1
            Cl1B -0.6 1.66 0 2
            Br1 -0.65 -1.82 0 .
            """
        let molecule = try XCTUnwrap(CDKCIFReader.read(text: text).first)
        XCTAssertEqual(molecule.atoms.map(\.element), ["C", "Cl", "Br"])
        XCTAssertEqual(molecule.bondCount, 2)
    }

    /// Rutile has no separate molecules, so the reader shows one unit cell.
    func testShowsTheUnitCellOfAnExtendedSolid() throws {
        let text = """
            data_rutile
            _chemical_name_common rutile
            _cell_length_a 4.594
            _cell_length_b 4.594
            _cell_length_c 2.959
            _cell_angle_alpha 90
            _cell_angle_beta 90
            _cell_angle_gamma 90
            loop_
            _space_group_symop_operation_xyz
            x,y,z
            -x,-y,z
            -y+1/2,x+1/2,z+1/2
            y+1/2,-x+1/2,z+1/2
            -x+1/2,y+1/2,-z+1/2
            x+1/2,-y+1/2,-z+1/2
            y,x,-z
            -y,-x,-z
            -x,-y,-z
            x,y,-z
            y+1/2,-x+1/2,-z+1/2
            -y+1/2,x+1/2,-z+1/2
            x+1/2,-y+1/2,z+1/2
            -x+1/2,y+1/2,z+1/2
            -y,-x,z
            y,x,z
            loop_
            _atom_site_label
            _atom_site_type_symbol
            _atom_site_fract_x
            _atom_site_fract_y
            _atom_site_fract_z
            Ti1 Ti4+ 0 0 0
            O1 O2- 0.3049 0.3049 0
            """
        let rutile = try XCTUnwrap(CDKCIFReader.read(text: text).first)
        XCTAssertEqual(counts(rutile), ["Ti": 2, "O": 4])
        XCTAssertFalse(rutile.bonds.isEmpty)
    }

    func testLeavesSaltIonsUnbondedAndCharged() throws {
        let text = """
            data_halite
            _cell_length_a 5.64
            _cell_length_b 5.64
            _cell_length_c 5.64
            loop_
            _atom_site_label
            _atom_site_fract_x
            _atom_site_fract_y
            _atom_site_fract_z
            Na1 0 0 0
            Cl1 0.5 0.5 0.5
            """
        let salt = try XCTUnwrap(CDKCIFReader.read(text: text).first)
        XCTAssertEqual(salt.atoms.map(\.element), ["Na", "Cl"])
        XCTAssertEqual(salt.atoms.map(\.charge), [1, -1])
        XCTAssertTrue(salt.bonds.isEmpty)
    }

    func testRejectsFilesWithoutAtoms() {
        XCTAssertThrowsError(try CDKCIFReader.read(text: "data_empty\n_cell_length_a 5\n"))
        XCTAssertThrowsError(try CDKCIFReader.read(text: "not a cif"))
    }

    // MARK: - mmCIF

    static let macromolecular = """
        data_1ABC
        _struct.title 'Glycine with acetate'
        loop_
        _atom_site.group_PDB
        _atom_site.id
        _atom_site.type_symbol
        _atom_site.label_atom_id
        _atom_site.label_alt_id
        _atom_site.label_comp_id
        _atom_site.label_asym_id
        _atom_site.label_seq_id
        _atom_site.Cartn_x
        _atom_site.Cartn_y
        _atom_site.Cartn_z
        _atom_site.pdbx_formal_charge
        _atom_site.pdbx_PDB_model_num
        ATOM   1  N N   . GLY A 1 -1.200 0.800 0.000 ? 1
        ATOM   2  C CA  . GLY A 1 0.000 0.000 0.000 ? 1
        ATOM   3  C C   . GLY A 1 1.250 0.850 0.000 ? 1
        ATOM   4  O O   A GLY A 1 1.300 2.070 0.000 ? 1
        ATOM   5  O O   B GLY A 1 1.900 1.900 0.300 ? 1
        ATOM   6  O OXT . GLY A 1 2.300 0.100 0.000 ? 1
        HETATM 7  C C   . ACT B . 10.000 0.000 0.000 ? 1
        HETATM 8  C CH3 . ACT B . 8.500 0.000 0.000 ? 1
        HETATM 9  O O   . ACT B . 10.600 1.080 0.000 ? 1
        HETATM 10 O OXT . ACT B . 10.600 -1.080 0.000 -1 1
        HETATM 11 ZN ZN . ZN  C . 20.000 0.000 0.000 2 1
        ATOM   12 N N   . GLY A 1 -1.300 0.900 0.100 ? 2
        """

    func testReadsTheFirstModelOfACoordinateFile() throws {
        let molecule = try XCTUnwrap(CDKCIFReader.read(text: Self.macromolecular).first)
        XCTAssertEqual(molecule.name, "Glycine with acetate")
        XCTAssertEqual(counts(molecule), ["N": 1, "C": 4, "O": 4, "Zn": 1])
        XCTAssertEqual(molecule.bondCount, 7)
        // The peptide carbonyl comes from the residue table, the acetate one from its geometry.
        XCTAssertEqual(doubleBonds(molecule), 2)
        XCTAssertEqual(molecule.atoms.first { $0.element == "Zn" }?.charge, 2)
        XCTAssertEqual(molecule.atoms.filter { $0.charge == -1 }.count, 1)
        XCTAssertEqual(molecule.atoms[1].externalID, "CA")
    }

    func testUsesComponentBondOrdersOfACoordinateFile() throws {
        let text =
            Self.macromolecular + """

                loop_
                _chem_comp_bond.comp_id
                _chem_comp_bond.atom_id_1
                _chem_comp_bond.atom_id_2
                _chem_comp_bond.value_order
                ACT C CH3 sing
                ACT C O sing
                ACT C OXT doub
                """
        let molecule = try XCTUnwrap(CDKCIFReader.read(text: text).first)
        let double = try XCTUnwrap(
            molecule.bonds.first { bond in
                bond.order == .double && [bond.a1, bond.a2].contains { molecule.atom(id: $0)?.externalID == "OXT" }
                    && [bond.a1, bond.a2].allSatisfy { $0 > 5 }
            })
        XCTAssertEqual(double.order, .double)
        XCTAssertEqual(doubleBonds(molecule), 2)
    }

    // MARK: - Chemical components

    func testReadsAChemicalComponentWithAromaticBondsAndCharges() throws {
        let text = """
            data_PYH
            _chem_comp.id PYH
            _chem_comp.name PYRIDINIUM
            loop_
            _chem_comp_atom.comp_id
            _chem_comp_atom.atom_id
            _chem_comp_atom.type_symbol
            _chem_comp_atom.charge
            _chem_comp_atom.pdbx_aromatic_flag
            _chem_comp_atom.model_Cartn_x
            _chem_comp_atom.model_Cartn_y
            _chem_comp_atom.model_Cartn_z
            _chem_comp_atom.pdbx_model_Cartn_x_ideal
            _chem_comp_atom.pdbx_model_Cartn_y_ideal
            _chem_comp_atom.pdbx_model_Cartn_z_ideal
            PYH N1 N 1 Y 11.390 0.000 0 1.390 0.000 0.5
            PYH C2 C 0 Y 10.695 1.204 0 0.695 1.204 0.5
            PYH C3 C 0 Y 9.305 1.204 0 -0.695 1.204 0.5
            PYH C4 C 0 Y 8.610 0.000 0 -1.390 0.000 0.5
            PYH C5 C 0 Y 9.305 -1.204 0 -0.695 -1.204 0.5
            PYH C6 C 0 Y 10.695 -1.204 0 0.695 -1.204 0.5
            PYH HN1 H 0 N 12.400 0.000 0 2.400 0.000 0.5
            loop_
            _chem_comp_bond.comp_id
            _chem_comp_bond.atom_id_1
            _chem_comp_bond.atom_id_2
            _chem_comp_bond.value_order
            _chem_comp_bond.pdbx_aromatic_flag
            PYH N1 C2 AROM Y
            PYH C2 C3 AROM Y
            PYH C3 C4 AROM Y
            PYH C4 C5 AROM Y
            PYH C5 C6 AROM Y
            PYH C6 N1 AROM Y
            PYH N1 HN1 SING N
            """
        let pyridinium = try XCTUnwrap(CDKCIFReader.read(text: text).first)
        XCTAssertEqual(pyridinium.name, "PYRIDINIUM")
        XCTAssertEqual(pyridinium.atomCount, 7)
        XCTAssertEqual(pyridinium.atoms[0].charge, 1)
        XCTAssertEqual(doubleBonds(pyridinium), 3)
        // Ideal coordinates win over model coordinates.
        XCTAssertEqual(Double(pyridinium.atoms[0].position.x), 1.39, accuracy: 1e-6)
        XCTAssertEqual(try XCTUnwrap(pyridinium.atoms[0].zPosition), 0.5, accuracy: 1e-6)
        XCTAssertEqual(key(pyridinium), key(try CDKSMILESReader.read(text: "C1=CC=[NH+]C=C1")[0]))
    }

    func testReadsEveryDataBlock() throws {
        let molecules = try CDKCIFReader.read(text: Self.urea + "\n" + Self.macromolecular)
        XCTAssertEqual(molecules.map(\.name), ["urea", "Glycine with acetate"])
    }

    // MARK: - Importer and writer

    func testImporterReadsCIFByExtensionAndByContent() throws {
        XCTAssertTrue(CDKFileImporter.supportedFileExtensions.contains("cif"))
        XCTAssertTrue(CDKFileImporter.supportedFileExtensions.contains("mmcif"))
        for fileExtension in ["cif", "mcif", "mmcif", "txt", nil] {
            let molecules = try CDKFileImporter.readMolecules(text: Self.urea, fileExtension: fileExtension)
            XCTAssertEqual(molecules.first?.atomCount, 8, fileExtension ?? "none")
        }
    }

    func testWriterRoundTripsStructuresThroughChemicalComponents() throws {
        for smiles in ["CC(=O)[O-]", "c1ccncc1", "C#N", "[2H]O[2H]", "C[N+](C)(C)C", "OC(=O)c1ccccc1O"] {
            let molecule = try XCTUnwrap(CDKSMILESReader.read(text: smiles).first)
            let text = try CDKFileExporter.write(molecule: molecule, as: .cif)
            let reread = try XCTUnwrap(CDKFileImporter.readMolecules(text: text, fileExtension: "cif").first)
            XCTAssertEqual(key(reread), key(molecule), smiles)
            XCTAssertFalse(key(reread).hasPrefix("Unavailable"), smiles)
        }
        let pair = try CDKSMILESReader.read(text: "CCO\nO")
        let text = try CDKCIFWriter.write(pair)
        XCTAssertEqual(try CDKCIFReader.read(text: text).map(\.atomCount), pair.map(\.atomCount))
        XCTAssertTrue(CDKFileExporter.supportedFileExtensions.contains("cif"))
    }

    func testWriterQuotesNames() throws {
        var molecule = try XCTUnwrap(CDKSMILESReader.read(text: "CCO").first)
        molecule.name = "5'-ethyl alcohol"
        let reread = try XCTUnwrap(CDKCIFReader.read(text: try CDKCIFWriter.write([molecule])).first)
        XCTAssertEqual(reread.name, "5'-ethyl alcohol")
    }
}
