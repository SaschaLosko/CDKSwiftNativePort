import XCTest

@testable import CDKSwiftNativePort

/// Structures rebuilt from a Standard InChI take their bond orders, hydrogens
/// and charges from the reference library, as Java CDK's `InChIToStructure`
/// does, so their identity survives every connection-table format.
final class InChIRebuildRoundTripTests: XCTestCase {
    private func key(_ molecule: Molecule) -> String {
        var uncached = molecule
        uncached.dataFields = [:]
        return CDKMoleculeIdentifierService.compute(for: uncached).inchiKey
    }

    func testRebuiltStructuresKeepTheirIdentityThroughEveryFormat() throws {
        let formats: [CDKFileExportFormat] = [.mol, .molV3000, .sdf, .isomericSmiles, .cxsmiles, .cml]
        for inchi in Self.chebiInChIs {
            let molecule = try XCTUnwrap(
                CDKFileImporter.readMolecules(text: inchi, fileExtension: "inchi").first, inchi)
            var uncached = molecule
            uncached.dataFields = [:]
            let rebuilt = CDKMoleculeIdentifierService.compute(for: uncached)
            XCTAssertEqual(rebuilt.inchi, inchi, "rebuilt structure")
            for format in formats {
                let text = try CDKFileExporter.write(molecules: [molecule], as: format)
                let fileExtension = try XCTUnwrap(
                    CDKFileExporter.formats.first { $0.format == format }?.primaryFileExtension)
                let reread = try XCTUnwrap(
                    CDKFileImporter.readMolecules(text: text, fileExtension: fileExtension).first)
                XCTAssertEqual(key(reread), rebuilt.inchiKey, "\(format): \(inchi)")
            }
        }
    }

    /// A V3000 export of a generated layout marks its unspecified alkenes as
    /// such, as V2000 does, instead of exporting the layout's geometry.
    func testV3000KeepsUnspecifiedAlkenesUnspecified() throws {
        let inchi = "InChI=1S/C9H9NO/c10-9(11)7-6-8-4-2-1-3-5-8/h1-7H,(H2,10,11)"
        let molecule = try XCTUnwrap(CDKFileImporter.readMolecules(text: inchi, fileExtension: "inchi").first)
        let text = try CDKFileExporter.write(molecules: [molecule], as: .molV3000)
        let reread = try XCTUnwrap(CDKFileImporter.readMolecules(text: text, fileExtension: "mol").first)
        XCTAssertTrue(reread.bonds.allSatisfy { $0.doubleBondStereo == nil })
    }

    /// CHEBI:197951 has a Z double bond in a bridged 10-membered ring. The ring
    /// layout squeezed both substituents of one alkene carbon onto one side of
    /// the bond, so the molfile and CDXML writers refused it; Java CDK 2.14.1
    /// lays it out with the configuration intact. The layout repair now places
    /// that carbon trigonally.
    func testMacrocycleAlkeneConfigurationSurvivesCTfileExport() throws {
        let inchi =
            "InChI=1S/C19H22O5/c1-9-4-15-13(18(9)22)3-2-10-5-11(20)6-12-7-17(21)16(8-14(10)15)19(23)24-12/h2-3,8-15,20H,4-7H2,1H3/b16-8-/t9-,10-,11-,12-,13+,14+,15+/m1/s1"
        let molecule = try XCTUnwrap(CDKFileImporter.readMolecules(text: inchi, fileExtension: "inchi").first)
        for format in [CDKFileExportFormat.mol, .molV3000, .sdf] {
            let text = try CDKFileExporter.write(molecules: [molecule], as: format)
            let reread = try XCTUnwrap(
                CDKFileImporter.readMolecules(
                    text: text, fileExtension: format == .sdf ? "sdf" : "mol"
                ).first)
            XCTAssertEqual(key(reread), "BYUKEFZLYIFNCB-IXYWQHHVSA-N", "\(format)")
        }
    }

    /// ChEBI 252 Standard InChIs (CC BY 4.0): CHEBI:16013, 39579, 63627, 214812
    /// and 229646 (thiophene, uracil, imidazole and pyrimidine systems and a
    /// salt), then 30 sampled structures that 1.4.70 rebuilt with other bond
    /// orders or hydrogens.
    private static let chebiInChIs = [
        "InChI=1S/C16H14O4S2/c1-11(17)19-10-13(20-12(2)18)5-6-14-7-8-16(22-14)15-4-3-9-21-15/h3-4,7-9,13H,10H2,1-2H3",
        "InChI=1S/C21H22N2O5/c24-9-10-27-15-23-13-18(20(25)22-21(23)26)11-17-7-4-8-19(12-17)28-14-16-5-2-1-3-6-16/h1-8,12-13,24H,9-11,14-15H2,(H,22,25,26)",
        "InChI=1S/C8H13N3O4S/c1-3-16(14,15)5-4-10-7(2)9-6-8(10)11(12)13/h6H,3-5H2,1-2H3",
        "InChI=1S/C39H57N5O9/c1-5-6-7-8-9-11-29(40-4)34(47)37(50)43-33(24(2)3)38(51)44-21-10-12-32(44)36(49)41-30(22-25-13-17-27(45)18-14-25)35(48)42-31(39(52)53)23-26-15-19-28(46)20-16-26/h13-20,24,29-34,40,45-47H,5-12,21-23H2,1-4H3,(H,41,49)(H,42,48)(H,43,50)(H,52,53)",
        "InChI=1S/C19H29N5O2.ClH/c1-19(2)14-16(25)24(17(26)15-19)9-4-3-8-22-10-12-23(13-11-22)18-20-6-5-7-21-18;/h5-7H,3-4,8-15H2,1-2H3;1H",
        "InChI=1S/C6H6O2/c1-5(7)6-3-2-4-8-6/h2-4H,1H3",
        "InChI=1S/C5H6O2/c1-2-3-4-5(6)7/h2-4H,1H2,(H,6,7)",
        "InChI=1S/C5H10NO2/c1-5(2)3-8-4-6(5)7/h3-4H2,1-2H3",
        "InChI=1S/C8H10O4/c1-5-3-2-4-6(9)8(5,12)7(10)11/h2-4,6,9,12H,1H3,(H,10,11)/p-1",
        "InChI=1S/C6H7N5O/c12-3-11-6-4-5(8-1-7-4)9-2-10-6/h1-2,12H,3H2,(H2,7,8,9,10,11)",
        "InChI=1S/C5H12N4O3/c6-3(4(10)11)1-2-12-9-5(7)8/h3H,1-2,6H2,(H,10,11)(H4,7,8,9)",
        "InChI=1S/C12H16O2/c1-14-10-6-5-9-12(13)11-7-3-2-4-8-11/h2-4,7-8H,5-6,9-10H2,1H3",
        "InChI=1S/C9H10O4/c10-7-3-1-6(2-4-7)8(11)5-9(12)13/h1-4,8,10-11H,5H2,(H,12,13)/p-1",
        "InChI=1S/C15H24/c1-11(2)6-5-9-15(4)13-8-7-12(3)14(15)10-13/h6-7,13-14H,5,8-10H2,1-4H3",
        "InChI=1S/C14H8Cl4O2/c15-8-3-1-7(2-4-8)11(14(17)18)9-5-6-10(16)13(20)12(9)19/h1-6,19-20H",
        "InChI=1S/C13H14ClNOS3/c14-11-3-1-10(2-4-11)12(16)9-19-13(17)15-5-7-18-8-6-15/h1-4H,5-9H2",
        "InChI=1S/C12H15NO3.ClH/c1-13-4-3-8-5-10-12(16-7-15-10)11(14-2)9(8)6-13;/h5H,3-4,6-7H2,1-2H3;1H",
        "InChI=1S/C13H14N4O2/c1-9-12(8-14-15-10(2)18)13(19)17(16-9)11-6-4-3-5-7-11/h3-8,14H,1-2H3,(H,15,18)",
        "InChI=1S/C16H14ClNO2/c1-2-9-20-15-8-3-12(16(19)10-15)11-18-14-6-4-13(17)5-7-14/h2-8,10-11,18H,1,9H2",
        "InChI=1S/C17H28O3/c1-3-10-15-13-14(2)16(20-15)11-8-6-4-5-7-9-12-17(18)19/h13H,3-12H2,1-2H3,(H,18,19)",
        "InChI=1S/C13H9F3N4O2/c14-13(15,16)9-3-1-2-8(6-9)12(21)22-20-11(17)10-7-18-4-5-19-10/h1-7H,(H2,17,20)",
        "InChI=1S/C19H14N2O2/c1-22-17-9-7-14(8-10-17)13-21-19-16(12-20)11-18(23-19)15-5-3-2-4-6-15/h2-11,13H,1H3",
        "InChI=1S/C13H15N5O2S/c1-8-6-15-9(7-14-8)11-16-17-13(21-11)18(2)12(19)10-4-3-5-20-10/h6-7,10H,3-5H2,1-2H3",
        "InChI=1S/C17H14O5/c18-13-3-1-10(2-4-13)5-12-9-22-17(21)16(12)11-6-14(19)8-15(20)7-11/h1-4,6-8,18-20H,5,9H2",
        "InChI=1S/C22H17BrO2/c23-22-15-18(2-1-16-5-11-20(24)12-6-16)4-10-19(22)9-3-17-7-13-21(25)14-8-17/h1-15,24-25H",
        "InChI=1S/C13H18N2O4/c16-12(9-19-10-13(17)18)15-7-3-11(4-8-15)14-5-1-2-6-14/h1-2,5-6,11H,3-4,7-10H2,(H,17,18)",
        "InChI=1S/C19H18N2O/c1-15-4-6-16(7-5-15)14-20-19(22)17-8-10-18(11-9-17)21-12-2-3-13-21/h2-13H,14H2,1H3,(H,20,22)",
        "InChI=1S/C17H13ClN2O2/c18-14-8-6-12(7-9-14)17-13(10-16(21)22)11-20(19-17)15-4-2-1-3-5-15/h1-9,11H,10H2,(H,21,22)/p-1",
        "InChI=1S/C20H18O4/c1-13-16(10-14-6-4-3-5-7-14)20(22)24-18(13)11-15-8-9-17(21)19(12-15)23-2/h3-9,11-12,21H,10H2,1-2H3",
        "InChI=1S/C16H21ClN2O3/c1-22-16(21)11-5-3-2-4-10-15(20)19-18-12-13-8-6-7-9-14(13)17/h6-9,12H,2-5,10-11H2,1H3,(H,19,20)",
        "InChI=1S/C22H28O4/c1-16(2)12-13-26-19-10-8-17(9-11-19)6-7-18-14-20(23-3)22(25-5)21(15-18)24-4/h8-12,14-15H,6-7,13H2,1-5H3",
        "InChI=1S/C20H19NO3/c22-18-10-9-13(11-19(18)23)17-12-20(24-14-5-1-2-6-14)15-7-3-4-8-16(15)21-17/h3-4,7-12,14,22-23H,1-2,5-6H2",
        "InChI=1S/C27H20N4O/c32-27(24-11-3-7-17-30-24,25-12-4-8-18-31-25)21-14-13-20(19-21)26(22-9-1-5-15-28-22)23-10-2-6-16-29-23/h1-19,32H",
        "InChI=1S/C18H34N4O7/c19-11-3-1-5-13-21(28)16(24)8-7-15(23)20-12-4-2-6-14-22(29)17(25)9-10-18(26)27/h28-29H,1-14,19H2,(H,20,23)(H,26,27)",
        "InChI=1S/C16H11O10P/c1-23-6-2-9(18)14-12(3-6)25-16(19)13-7-4-11(26-27(20,21)22)8(17)5-10(7)24-15(13)14/h2-5,17-18H,1H3,(H2,20,21,22)/p-3",
    ]
}
