import XCTest

@testable import CDKSwiftNativePort

/// Tetrahedral stereochemistry through SMILES, molfile, CML and InChI, against
/// Java CDK 2.14.1 output and ChEBI references. Identities are computed from
/// the structures, never from cached source text.
final class SmilesTetrahedralStereoTests: XCTestCase {
    private let generator = CDKSmilesGenerator(flavor: [.useAromaticSymbols, .isomeric, .strict])

    private func key(_ molecule: Molecule) throws -> String {
        var uncached = molecule
        uncached.dataFields = [:]
        return CDKMoleculeIdentifierService.compute(for: uncached).inchiKey
    }

    private func smilesKey(_ smiles: String) throws -> String {
        try key(XCTUnwrap(CDKFileImporter.readMolecules(text: smiles, fileExtension: "smi").first))
    }

    /// Wedged ChEBI drawings: the molfile reproduces the ChEBI InChIKey, and the
    /// SMILES written here encodes the same stereochemistry as Java CDK's.
    func testIsomericSmilesFromWedgedMolfilesMatchJavaCDK() throws {
        let url = try XCTUnwrap(
            Bundle.module.url(
                forResource: "JavaStereoReference", withExtension: "sdf", subdirectory: "JavaStereoReference"))
        let records = try String(contentsOf: url, encoding: .utf8).components(separatedBy: "$$$$\n")
            .filter { $0.contains("M  END") }
        XCTAssertEqual(records.count, 80)
        func field(_ name: String, in record: String) throws -> String {
            let marker = "> <\(name)>\n"
            let range = try XCTUnwrap(record.range(of: marker), name)
            return String(record[range.upperBound...].prefix { $0 != "\n" })
        }
        for record in records {
            let id = try field("ChEBI ID", in: record)
            let molblock = String(record[..<record.range(of: "M  END")!.upperBound]) + "\n"
            let molecule = try XCTUnwrap(
                CDKFileImporter.readMolecules(text: molblock, fileExtension: "mol").first, id)
            let molfileKey = try key(molecule)
            XCTAssertEqual(molfileKey, try field("ChEBI Standard InChIKey", in: record), id)
            let smiles = generator.create(molecule)
            XCTAssertEqual(try smilesKey(smiles), molfileKey, "\(id): \(smiles)")
            XCTAssertEqual(
                try smilesKey(field("Java CDK 2.14.1 isomeric SMILES", in: record)), molfileKey, id)
        }
    }

    func testWrittenConfigurationFollowsTheWrittenNeighborOrder() throws {
        let parser = CDKSmilesParser(flavor: .cdkDefault, generateCoordinates: false)
        // L-alanine, written from different roots and branch orders.
        for input in ["N[C@@H](C)C(=O)O", "C[C@H](N)C(=O)O", "OC(=O)[C@@H](N)C", "[C@@H](C)(N)C(O)=O"] {
            let smiles = generator.create(try parser.parseSmiles(input))
            XCTAssertEqual(try smilesKey(smiles), "QNAYBMKLOCPYGJ-REOHCLBHSA-N", "\(input) -> \(smiles)")
        }
        // Ring closures count at the position of their digit.
        let decalin = generator.create(try parser.parseSmiles("C1CC[C@H]2CCCC[C@@H]2C1"))
        XCTAssertEqual(try smilesKey(decalin), try smilesKey("C1CC[C@H]2CCCC[C@@H]2C1"))
        XCTAssertNotEqual(try smilesKey(decalin), try smilesKey("C1CC[C@H]2CCCC[C@H]2C1"))
    }

    /// A lone pair stands where an implicit hydrogen would, so sulfoxide and
    /// phosphine centers keep their configuration through SMILES and InChI.
    func testLonePairCentersKeepTheirConfiguration() throws {
        let parser = CDKSmilesParser(flavor: .cdkDefault, generateCoordinates: false)
        for (first, second) in [
            ("C[S@](=O)CC", "C[S@@](=O)CC"), ("C[P@](F)Cl", "C[P@@](F)Cl"), ("[S@](C)(=O)CC", "[S@@](C)(=O)CC"),
        ] {
            let a = try smilesKey(first)
            XCTAssertNotEqual(a, try smilesKey(second), first)
            XCTAssertEqual(try smilesKey(generator.create(try parser.parseSmiles(first))), a, first)
        }
        // Both spellings of one sulfoxide configuration agree.
        XCTAssertEqual(try smilesKey("C[S@](=O)CC"), try smilesKey("[S@@](C)(=O)CC"))
    }

    /// Stereocenters are bracketed with their hydrogen count, and organic atoms
    /// with a stated default count are not.
    func testBracketAtomsStateTheirHydrogens() throws {
        let parser = CDKSmilesParser(flavor: .cdkDefault, generateCoordinates: false)
        XCTAssertEqual(generator.create(try parser.parseSmiles("[CH3][CH2]O")), "CCO")
        XCTAssertEqual(generator.create(try parser.parseSmiles("C[NH3+]")), "C[NH3+]")
        XCTAssertEqual(generator.create(try parser.parseSmiles("[Br-]")), "[Br-]")
        let erythritol = generator.create(try parser.parseSmiles("OC[C@@H](O)[C@@H](O)CO"))
        XCTAssertFalse(erythritol.contains("[C@]") || erythritol.contains("[C@@]"), erythritol)
        XCTAssertEqual(try smilesKey(erythritol), "UNXHWFMMPAWVPI-ZXZARUISSA-N")
    }

    /// SMILES atoms keep their default valence next to explicit hydrogen atoms.
    func testExplicitHydrogenAtomsDoNotRemoveImplicitHydrogens() throws {
        XCTAssertEqual(try smilesKey("C1=CC=CC=C1C([H])=O"), try smilesKey("C1=CC=CC=C1C=O"))
        XCTAssertEqual(try smilesKey("N([H])CC(=O)O"), try smilesKey("NCC(=O)O"))
    }

    /// Structures that list every hydrogen as an atom (CML from name translation)
    /// keep radical centers without added hydrogens.
    func testHydrogenCompleteCMLKeepsRadicalCenters() throws {
        let cml = """
            <cml><molecule id="m1"><atomArray>
            <atom id="a1" elementType="C"/><atom id="a2" elementType="C"/>
            <atom id="a3" elementType="H"/><atom id="a4" elementType="H"/><atom id="a5" elementType="H"/>
            <atom id="a6" elementType="H"/><atom id="a7" elementType="H"/>
            </atomArray><bondArray>
            <bond atomRefs2="a1 a2" order="S"/><bond atomRefs2="a1 a3" order="S"/><bond atomRefs2="a1 a4" order="S"/>
            <bond atomRefs2="a1 a5" order="S"/><bond atomRefs2="a2 a6" order="S"/><bond atomRefs2="a2 a7" order="S"/>
            </bondArray></molecule></cml>
            """
        let ethyl = try XCTUnwrap(CDKFileImporter.readMolecules(text: cml, fileExtension: "cml").first)
        var uncached = ethyl
        uncached.dataFields = [:]
        XCTAssertEqual(
            try CDKInChIOfficialLibraryGenerator.generate(for: uncached).inchi, "InChI=1S/C2H5/c1-2/h1H2,2H3")
    }

    /// 2D drawings are read from their wedges; atom parity alone does not define
    /// stereochemistry there, as in CDK and InChI.
    func testAtomParityIsIgnoredIn2DMolfiles() throws {
        let molfile = """

              CDK

              5  4  0  0  0  0            999 V2000
                0.0000    0.0000    0.0000 C   0  0  1  0  0  0  0  0  0  0  0  0
                1.2990    0.7500    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0
               -1.2990    0.7500    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0
                0.0000   -1.5000    0.0000 Br  0  0  0  0  0  0  0  0  0  0  0  0
                0.0000    1.5000    0.0000 I   0  0  0  0  0  0  0  0  0  0  0  0
              1  2  1  0  0  0  0
              1  3  1  0  0  0  0
              1  4  1  0  0  0  0
              1  5  1  0  0  0  0
            M  END
            """
        let molecule = try XCTUnwrap(CDKFileImporter.readMolecules(text: molfile, fileExtension: "mol").first)
        XCTAssertTrue(CDKTetrahedralStereoPerception.centers(in: molecule).isEmpty)
        XCTAssertFalse(generator.create(molecule).contains("@"))
    }

    /// Repeated bond lines (found by fuzzing a ChEBI molfile) leave the alkene
    /// and the wedged center unspecified instead of trapping.
    func testRepeatedBondsDoNotTrapStereoPerception() throws {
        let molfile = """

              CDK

              5  6  0  0  0  0            999 V2000
                0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
                1.2990    0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
                2.5981    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
                3.8971    0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
               -1.2990    0.7500    0.0000 F   0  0  0  0  0  0  0  0  0  0  0  0
              1  2  1  0  0  0  0
              1  2  1  1  0  0  0
              2  3  2  0  0  0  0
              3  4  1  0  0  0  0
              1  5  1  0  0  0  0
              1  5  1  6  0  0  0
            M  END
            """
        let molecule = try XCTUnwrap(CDKFileImporter.readMolecules(text: molfile, fileExtension: "mol").first)
        XCTAssertTrue(molecule.bonds.allSatisfy { $0.doubleBondStereo == nil })
        XCTAssertTrue(CDKTetrahedralStereoPerception.centers(in: molecule).isEmpty)
        _ = generator.create(molecule)
    }

    /// Structures rebuilt from a Standard InChI keep their tetrahedral and
    /// double-bond stereochemistry through every connection-table format. The
    /// writers draw wedges that read back as the stored configurations.
    func testInChIRebuiltStereochemistrySurvivesEveryFormat() throws {
        let formats: [CDKFileExportFormat] = [.mol, .molV3000, .sdf, .isomericSmiles, .cxsmiles, .cml]
        for inchi in Self.chebiInChIs {
            let molecule = try XCTUnwrap(
                CDKFileImporter.readMolecules(text: inchi, fileExtension: "inchi").first, inchi)
            let expected = try key(molecule)
            var uncached = molecule
            uncached.dataFields = [:]
            XCTAssertEqual(try CDKInChIOfficialLibraryGenerator.generate(for: uncached).inchi, inchi)
            var drawing = molecule
            drawing.coordinatesAreGenerated = false
            for (center, stored) in CDKTetrahedralStereoPerception.centers(in: molecule) {
                let drawn = try XCTUnwrap(
                    CDKTetrahedralStereoPerception.centers(in: drawing)[center], "\(inchi) atom \(center)")
                XCTAssertEqual(drawn.isAnticlockwise(listing: stored.ligands), stored.anticlockwise, inchi)
            }
            for format in formats {
                let text = try CDKFileExporter.write(molecules: [molecule], as: format)
                let fileExtension = try XCTUnwrap(
                    CDKFileExporter.formats.first { $0.format == format }?.primaryFileExtension)
                let reread = try XCTUnwrap(
                    CDKFileImporter.readMolecules(text: text, fileExtension: fileExtension).first)
                XCTAssertEqual(try key(reread), expected, "\(format): \(inchi)")
            }
        }
    }

    /// ChEBI 252 Standard InChIs with tetrahedral, and some with double-bond,
    /// stereochemistry (CC BY 4.0).
    private static let chebiInChIs = [
        "InChI=1S/C5H7NO3/c7-4-2-1-3(6-4)5(8)9/h3H,1-2H2,(H,6,7)(H,8,9)/t3-/m0/s1",
        "InChI=1S/C6H12O5/c1-3(8)5(10)6(11)4(9)2-7/h2-6,8-11H,1H3/t3-,4-,5-,6-/m0/s1",
        "InChI=1S/C7H14O4/c1-5(9)7(10)6(11-2)3-4-8/h4-7,9-10H,3H2,1-2H3/t5-,6-,7+/m1/s1",
        "InChI=1S/C6H8O6/c7-1-2(8)5-3(9)4(10)6(11)12-5/h2,4-5,7-8,10H,1H2/t2-,4-,5+/m0/s1",
        "InChI=1S/C5H10N2O3/c6-3(5(9)10)1-2-4(7)8/h3H,1-2,6H2,(H2,7,8)(H,9,10)/p+1/t3-/m0/s1",
        "InChI=1S/C6H11N3O4/c7-6(8)9-3(5(12)13)1-2-4(10)11/h3H,1-2H2,(H,10,11)(H,12,13)(H4,7,8,9)/t3-/m0/s1",
        "InChI=1S/C9H17NO5/c1-9(2,5-11)7(14)8(15)10-4-3-6(12)13/h7,11,14H,3-5H2,1-2H3,(H,10,15)(H,12,13)/p-1/t7-/m0/s1",
        "InChI=1S/C6H15N4O5P/c7-4(5(11)12)2-1-3-9-6(8)10-16(13,14)15/h4H,1-3,7H2,(H,11,12)(H5,8,9,10,13,14,15)/t4-/m0/s1",
        "InChI=1S/C14H22O2/c1-8(2)10-4-5-11-7-13(15)14(16)9(3)12(11)6-10/h9-10,13-16H,1,4-7H2,2-3H3/t9-,10+,13+,14+/m0/s1",
        "InChI=1S/C15H20N2O/c18-15-6-3-5-14-11-8-12(10-17(14)15)13-4-1-2-7-16(13)9-11/h3,5-6,11-13H,1-2,4,7-10H2/t11?,12?,13-/m0/s1",
        "InChI=1S/C19H22N2O/c1-2-19-9-5-10-20-11-8-14-13-6-3-4-7-15(13)21(16(22)12-19)17(14)18(19)20/h3-4,6-7,18H,2,5,8-12H2,1H3/t18-,19+/m1/s1",
        "InChI=1S/C15H20O4/c1-8(7-16)15-12(18)6-10-4-5-11(17)9(2)14(10,3)13(15)19-15/h6,9,11,13,16-17H,1,4-5,7H2,2-3H3/t9-,11+,13+,14+,15-/m0/s1",
        "InChI=1S/C18H31NO4/c1-2-3-4-5-6-7-8-9-10-11-15(20)14-17(21)19-16-12-13-23-18(16)22/h7-8,15-16,20H,2-6,9-14H2,1H3,(H,19,21)/b8-7-/t15?,16-/m0/s1",
        "InChI=1S/C20H26O3/c1-11-6-13-8-12(2)15(21)9-16-19(3,4)10-17(22)20(16,5)18(23)14(13)7-11/h6,8,11,14,16H,7,9-10H2,1-5H3/b12-8-/t11-,14-,16+,20-/m0/s1",
        "InChI=1S/C20H22O6/c1-9(2)8-14(22)25-18-15-11(4)19(24)26-17(15)16(23)10(3)12-6-7-13(21)20(12,18)5/h6-8,10,12,15,17-18H,4H2,1-3,5H3/t10-,12-,15+,17-,18-,20-/m0/s1",
        "InChI=1S/C21H23NO5/c1-22-9-14-12(4-5-16(24-2)21(14)25-3)19-15(23)6-11-7-17-18(27-10-26-17)8-13(11)20(19)22/h4-5,7-8,15,19-20,23H,6,9-10H2,1-3H3/t15-,19-,20+/m0/s1",
        "InChI=1S/C13H21NO10/c1-5(16)14-9-8(23-6(2)17)3-13(22,12(20)21)24-11(9)10(19)7(18)4-15/h7-11,15,18-19,22H,3-4H2,1-2H3,(H,14,16)(H,20,21)/t7-,8+,9-,10-,11-,13?/m1/s1",
        "InChI=1S/C18H24N2O5/c1-12(16(21)20-11-5-8-15(20)18(24)25)19-14(17(22)23)10-9-13-6-3-2-4-7-13/h2-4,6-7,12,14-15,19H,5,8-11H2,1H3,(H,22,23)(H,24,25)/t12-,14-,15-/m0/s1",
        "InChI=1S/C26H34O7/c1-16(28)33-18-5-10-24(15-27)20-6-9-23(2)19(17-3-4-22(29)32-14-17)8-12-26(23,31)21(20)7-11-25(24,30)13-18/h3-4,14-15,18-21,30-31H,5-13H2,1-2H3/t18-,19+,20-,21+,23+,24-,25-,26-/m0/s1",
        "InChI=1S/C23H37NO6S/c24-19(23(29)30)18-31-21(20(26)14-13-16-22(27)28)15-11-9-7-5-3-1-2-4-6-8-10-12-17-25/h2-5,7,9,11,15,19-21,25-26H,1,6,8,10,12-14,16-18,24H2,(H,27,28)(H,29,30)/b4-2-,5-3-,9-7+,15-11+/t19-,20-,21+/m0/s1",
        "InChI=1S/C15H25N3O14P2/c1-6-7(19)4-8(20)14(29-6)31-34(26,27)32-33(24,25)28-5-9-11(21)12(22)13(30-9)18-3-2-10(16)17-15(18)23/h2-3,6-9,11-14,19-22H,4-5H2,1H3,(H,24,25)(H,26,27)(H2,16,17,23)/t6-,7+,8-,9-,11-,12-,13-,14?/m1/s1",
        "InChI=1S/C37H66O7/c1-3-4-5-6-7-11-14-17-20-31(39)33-22-24-35(43-33)36-25-23-34(44-36)32(40)21-18-15-12-9-8-10-13-16-19-30(38)27-29-26-28(2)42-37(29)41/h26,28,30-36,38-40H,3-25,27H2,1-2H3/t28-,30-,31+,32+,33+,34+,35+,36+/m0/s1",
        "InChI=1S/C26H36O8/c1-15(11-12-18-17(3)10-7-13-26(18,4)5)8-6-9-16(2)14-19(27)33-25-22(30)20(28)21(29)23(34-25)24(31)32/h6,8-9,11-12,14,20-23,25,28-30H,7,10,13H2,1-5H3,(H,31,32)/b9-6+,12-11+,15-8+,16-14+/t20-,21-,22+,23-,25+/m0/s1",
        "InChI=1S/C40H56O2/c1-29(17-13-19-31(3)21-23-37-33(5)25-35(41)27-39(37,7)8)15-11-12-16-30(2)18-14-20-32(4)22-24-38-34(6)26-36(42)28-40(38,9)10/h11-24,35-36,41-42H,25-28H2,1-10H3/b12-11+,17-13+,18-14+,23-21+,24-22+,29-15+,30-16+,31-19+,32-20+/t35-,36-/m1/s1",
    ]
}
