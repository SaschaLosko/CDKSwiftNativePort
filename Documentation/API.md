# API Reference

This document summarizes the public integration surface of
`CDKSwiftNativePort`. It is organized around the way host applications
typically consume the package: model, layout, rendering, identifiers,
descriptors, and IO.

## 1. Core Domain Model

Defined in [`Molecule.swift`](../Sources/CDKSwiftNativePort/Molecule.swift),
[`Atom.swift`](../Sources/CDKSwiftNativePort/Atom.swift),
[`Bond.swift`](../Sources/CDKSwiftNativePort/Bond.swift) and
[`ChemistryTypes.swift`](../Sources/CDKSwiftNativePort/ChemistryTypes.swift).
Errors live in [`ChemError.swift`](../Sources/CDKSwiftNativePort/ChemError.swift).
These file boundaries do not change the public API.

### Primary value types

- `Molecule`
- `Atom`
- `Bond`
- `MoleculeSgroup`
- `MoleculeSgroupBracket`

### Supporting enums and value types

- `ChemFormat`
- `BondOrder`
- `BondStereo`
- `BondTopology`
- `BondQueryType`
- `AtomChirality`
- `CDKTetrahedralStereo` (a center, its four ordered ligands and `@`/`@@`
  winding) and `CDKTetrahedralStereoPerception.centers(in:)`, which reads them
  from drawn wedges or stored configurations
- `AtomQueryType`
- `CxCoordinate`
- `CxRadicalType`
- `ChemError`

### Common `Molecule` helpers

- graph queries:
  - `atom(id:)`
  - `bonds(forAtom:)`
  - `bond(between:and:)`
  - `neighbors(of:)`
- chemistry/layout helpers:
  - `implicitHydrogenCount(for:)`
  - `simpleCycles(maxSize:)`
  - `aromaticDisplayRings()`
  - `aromaticDisplayBondIDs()`
  - `boundingBox()`
- metadata:
  - `dataFields`
  - `orderedDataFieldNames`
  - `dataFieldValues(named:)`
  - `appendDataFieldValue(_:named:)`

## 2. Layout and Rendering

### 2.1 Layout

- `Depiction2DGenerator.generate(for:) -> Molecule`

Use this to generate or normalize 2D coordinates before depiction or export.

### 2.2 Rendering configuration

- `RenderStyle`
- `CDKHighlightStyle`
- `CDKAtomColoringMode`
- `CDKAromaticDisplayMode`
- `CDKRenderColor`
- `CDKRenderingStyleResolver`
- `CDKRenderer3DModel`
- `CDK3DAtomColorPalette`

Important `RenderStyle` controls include:

- carbon visibility
- implicit/explicit hydrogen visibility
- atom IDs and atom-map numbers
- highlight mode
- aromatic display mode
- bond width, font size, and padding

### 2.3 SVG depiction

- `CDKDepictionGenerator.toSVG(molecule:style:canvasSize:includeBackground:) -> String`

The SVG path includes:

- normal molecule depiction
- query atom/query bond visuals
- Markush legends and link-node annotations
- non-Markush Sgroup bracket annotations
- aromatic circle mode
- highlight styles

### 2.4 Renderer-neutral scene generation

- `CDKMetalDepictionSceneBuilder.build(molecule:style:canvasRect:zoom:pan:rotationDegrees:minimumLabelFontSize:includeAromaticCarbonLabelsWhenCarbonsHidden:includeTerminalCarbonLabelsWhenCarbonsHidden:) -> CDKMetalDepictionScene`
- `CDKMetalReactionDepictionSceneBuilder.build(reaction:style:canvasRect:zoom:pan:rotationDegrees:highlightedParticipant:withOuterGlowHighlight:) -> CDKMetalDepictionScene`
- `CDKDepictionLabelLayout(text:fontSize:italicized:)` shapes labels on Core
  Text platforms. Use its ink bounds, centered drawing, and centered outlines
  to match the scene builder's label placement and bond clearance.
- `CDKMetalReactionDepictionSceneBuilder.participant(at:in:style:canvasRect:zoom:pan:rotationDegrees:) -> CDKReactionParticipantSelection?`

These scene builders do not require `MetalKit`. They return geometry and label
data for host-owned rendering pipelines.

3D host renderers can use `CDKMetal3DSceneBuilder.build(molecule:rendererModel:)`
to obtain atom-sphere and bond-cylinder scene data. `CDKRenderer3DModel` exposes
`CDK3DRepresentationMode`, ball-and-stick radii, atom coloring, bond coloring,
and `CDK3DAtomColorPalette`. The default `.ballAndStick` representation emits
covalent-radius atom spheres plus bond cylinders. The `.spaceFilling`
representation emits atom spheres at van der Waals radii and omits bond
cylinders. The built-in 3D atom palettes include Jmol, CPK, Okabe-Ito, Viridis,
Cividis, Magma, Inferno, Plasma, ColorBrewer Set2/Dark2, CARTO Safe/Vivid, and
Matplotlib Tab10/Tab20.

### 2.5 Scene data types

- `CDKMetalDepictionScene`
  - `BackgroundBox`
  - `LineSegment`
  - `AtomLabel`
- `CDKMetal3DScene`
  - `AtomSphere`
  - `BondCylinder`
- `CDKReactionParticipantSelection`

### 2.6 Historical compatibility symbol

- `CDKStandardGenerator`

This symbol is currently retained as a compatibility name only. The active
public rendering APIs are `CDKDepictionGenerator` and the scene builders above.

## 3. SMILES, CXSMILES, and Reactions

### 3.1 SMILES parser/generator

- `CDKSmilesParser`
  - `parseSmiles(_:)`
  - `parseCoreSmiles(_:)`
  - `parseReactionSmiles(_:)`
- `CDKSmilesParserFactory.shared.newSmilesParser(flavor:)`
- `CDKSmilesGenerator`
  - `create(_ molecule:)`
  - `create(_ reaction:)`
- `CDKSmilesGeneratorFactory.shared.newSmilesGenerator(flavor:)`
- `CDKSmiFlavor`

### 3.2 CXSMILES support

- `CDKCxSmilesState`
- `CDKCxSmilesParser`
  - `split(_:enabled:)`
  - `apply(to:state:)`
  - `applyAtomLabels(to:state:)`
  - `applyAtomValues(to:state:)`
  - `applyCoordinates(to:state:)`
  - `applyRadicals(to:state:)`
  - `applyStereoMetadata(to:state:)`
  - `applyLigandOrdering(to:state:)`
  - `applyHighlights(to:state:)`
  - `applySgroups(to:state:)`
  - `applyLinkNodes(to:state:)`

Current CX support includes:

- atom labels and atom values
- coordinates
- radicals
- enhanced stereo metadata
- fragment grouping
- ligand ordering
- highlight layers
- Sgroups
- link nodes and Markush `RG:` data

### 3.3 Reaction model

- `CDKReactionRole`
- `CDKReactionParticipant`
- `CDKReaction`
- `CDKReactionSet`
- `CDKReactionSetMember`
- `CDKReactionList`
- `CDKReactionListEntry`
- `CDKReactionScheme`
- `CDKReactionSchemeEntry`
- `CDKReactionHierarchy`
- `CDKReactionParticipantSelection`

## 4. InChI

- `CDKInChIGeneratorFactory.shared`
  - `getInChIToStructure(_:)`
  - `getInChIGenerator(_:)`
- `CDKInChIToStructure`
  - `getStatus()`
  - `getMessage()`
  - `getAtomContainer()`
- `CDKInChIGenerator`
  - `getStatus()`
  - `getMessage()`
  - `getInchi()`
  - `getInchiKey()`
  - `getAuxInfo()`
- `CDKInChIStatus`

## 4.1 RInChI

- `CDKRInChIOptions`
- `CDKRInChIStatus`
- `CDKRInChIGenerator`
  - `generate(_:)`
  - `getStatus()`
  - `getMessages()`
  - `getRInChI()`
  - `getAuxInfo()`
  - `getLongRInChIKey()`
  - `getShortRInChIKey()`
  - `getWebRInChIKey()`
- `CDKRInChIDecomposition`
  - `decompose()`
  - `getStatus()`
  - `getMessages()`
  - `getReactionDirection()`
  - `getComponents()`
  - `decomposeRAuxInfo(_:)`
- `CDKRInChIDecompositionComponent`
- `CDKRInChIToReaction`
  - `getStatus()`
  - `getMessages()`
  - `getReaction()`

## 5. Unified Import APIs

### 5.1 Import facade

- `CDKFileImporterFormat`
- `CDKFileImporter`
  - `formats`
  - `supportedFileExtensions`
  - `supportedUTIIdentifiers`
  - `supports(fileExtension:)`
  - `preferredInputFormat(forFileExtension:text:)`
  - `readMolecules(from:)`
  - `readMolecules(text:fileExtension:)`
  - `readReaction(from:)`
  - `readReaction(text:fileExtension:)`
  - `readReactionHierarchy(from:)`
  - `readReactionHierarchy(text:fileExtension:)`
  - `readReactionSet(from:)`
  - `readReactionSet(text:fileExtension:)`
  - `looksLikeReaction(text:fileExtension:)`

### 5.2 Supported molecule readers

- MDL:
  - `CDKMDLReader`
  - `CDKMDLV2000Reader`
  - `CDKMDLV3000Reader`
  - `CDKMDLV3000Scaffold`
  - `CDKIteratingSDFReader`
- SMILES:
  - `CDKSMILESReader`
- InChI:
  - `CDKInChIReader`
- MOL2 / PDB / XYZ:
  - `CDKMol2Reader`
  - `CDKPDBReader`
  - `CDKXYZReader`
- CIF / mmCIF:
  - `CDKCIFReader` reads one molecule per data block from small-molecule CIF,
    mmCIF coordinate files and mmCIF chemical components. Chemical components
    keep their bond orders and charges. Coordinate-only structures get bonds
    from interatomic distances and bond orders from the file's
    `_chem_comp_bond` records, the standard residues, or the local geometry. A
    small-molecule structure is completed by its symmetry operations when the
    asymmetric unit holds part of a molecule; an extended solid shows one unit
    cell. Only the first model and the first alternative position are read.
- CML:
  - `CDKCMLReader`
- reaction readers:
  - `CDKCMLReactionReader`
    - `readHierarchy(text:)`
    - `readReactionList(text:)`
    - `readReactionScheme(text:)`
    - `readReactionSet(text:)`
  - `CDKRInChIReader`
  - `CDKRXNReader`
    - `Mode`
    - `Options`
    - `readReaction(text:options:)`
    - `readReactions(text:options:)`
    - `read(text:options:)`
  - `CDKRXNV3000Reader`
  - `CDKRDFReader`

### 5.3 File access helper

- `CDKFileAccess`
  - `withReadableURL(at:_:)`
  - `readData(from:)`
  - `decodeText(from:)`

This is the package-level, sandbox-aware file access helper used by importer
and extension-style host integrations.

## 6. Unified Export APIs

### 6.1 Export facade

- `CDKFileExportFormat`
- `CDKFileExporterFormat`
- `CDKFileExportOptions`
- `CDKFileExporter`
  - `formats`
  - `supportedFileExtensions`
  - `supportedUTIIdentifiers`
  - `format(forFileExtension:)`
  - `format(forUTIIdentifier:)`
  - `write(molecule:as:options:)`
  - `write(molecules:as:options:)`
  - `write(reaction:as:options:)`
  - `write(reactions:as:options:)`
  - `write(reactionHierarchy:as:options:)`
  - `write(reactionSet:as:options:)`
  - `write(reactionList:as:options:)`
  - `write(reactionScheme:as:options:)`
  - `write(molecule:to:as:options:)`
  - `write(molecules:to:as:options:)`

`CDKFileExportFormat` currently includes:

- `.mol`
- `.molV3000`
- `.sdf`
- `.smiles`
- `.isomericSmiles`
- `.inchi`
- `.rinchi`
- `.mol2`
- `.pdb`
- `.cif` (mmCIF chemical components)
- `.xyz`
- `.cml`
- `.rxn`
- `.rdf`
- `.svg`

### 6.2 External format extensions

ChemDraw codecs are not distributed by CDKSwiftNativePort. Applications can build
external readers and writers using the public Molecule and CDKReaction models.
Legacy CDX/CDXML entry points throw an unsupported-format error.

### 6.3 Format-specific writers

- MDL / SDF:
  - `CDKMDLV2000Writer`
  - `CDKMDLV3000Writer`
  - `CDKSDFWriter`
  - `CDKSDFWriterOptions`
- SMILES / InChI:
  - `CDKSMILESWriter`
  - `CDKInChIWriter`
  - `CDKRInChIWriter`
- MOL2 / PDB / XYZ / CML:
  - `CDKMol2Writer`
  - `CDKPDBWriter`
  - `CDKXYZWriter`
  - `CDKCMLWriter`
  - `CDKCIFWriter` (mmCIF chemical components with bond orders and charges)
- reaction writers:
  - `CDKCMLReactionWriter`
    - `write(_ hierarchy:)`
    - `write(_ set:)`
    - `write(_ list:)`
    - `write(_ scheme:)`
  - `CDKRXNWriter`
    - `Options`
    - `write(reaction:options:)`
    - `write(reactions:options:)`
  - `CDKRDFWriter`
    - `Options`
    - `write(reaction:options:)`
    - `write(reactions:options:)`

## 6.3 Reaction utilities

- `CDKReactionRole`
- `CDKReactionDirection`
- `CDKReactionParticipant`
- `CDKReaction`
- `CDKReactionSet`
- `CDKReactionList`
- `CDKReactionScheme`
- `CDKReactionHierarchy`
- `CDKReactionAtomReference`
- `CDKReactionBondReference`
- `CDKReactionChemObject`
- `CDKReactionManipulator`
  - `getAtomCount(_:)`
  - `getBondCount(_:)`
  - `getAllMolecules(_:)`
  - `getAllAtomContainers(_:)`
  - `getAllReactants(_:)`
  - `getAllAgents(_:)`
  - `getAllProducts(_:)`
  - `setAtomProperties(_:key:value:)`
  - `getAllChemObjects(_:)`
  - `reverse(_:)`
  - `getAllIDs(_:)`
  - `getRelevantAtomContainer(_:atom:)`
  - `getRelevantAtomContainer(_:bond:)`
  - `removeAtomAndConnectedElectronContainers(_:_:)`
  - `removeElectronContainer(_:_:)`
  - `getMappedChemObject(_:_:)`
  - `findMappedBonds(_:)`
  - `perceiveAtomTypesAndConfigureAtoms(_:)`
  - `perceiveAtomTypesAndConfigureUnsetProperties(_:)`
  - `clearAtomConfigurations(_:)`
  - `toMolecule(_:)`
  - `toReaction(_:)`
- `CDKReactionSetManipulator`
  - `getAtomCount(_:)`
  - `getBondCount(_:)`
  - `getAllMolecules(_:)`
  - `getAllAtomContainers(_:)`
  - `setAtomProperties(_:key:value:)`
  - `getAllChemObjects(_:)`
  - `getAllIDs(_:)`
  - `getRelevantReaction(_:atom:)`
  - `getRelevantReaction(_:bond:)`
  - `getRelevantAtomContainer(_:atom:)`
  - `getRelevantAtomContainer(_:bond:)`
  - `removeAtomAndConnectedElectronContainers(_:_:)`
  - `removeElectronContainer(_:_:)`
  - `getRelevantReactions(_:,molecule:)`
  - `getRelevantReactionsAsReactant(_:,molecule:)`
  - `getRelevantReactionsAsProduct(_:,molecule:)`
  - `getReactionByAtomContainerID(_:,id:)`
  - `getReactionByReactionID(_:,id:)`
- `CDKReactionSchemeManipulator`
  - `getAllAtomContainers(_:)`
  - `getAllAtomContainers(_:accumulatingInto:)`
  - `getAllIDs(_:)`
  - `getAllReactions(_:)`
  - `createReactionScheme(_:)`
  - `extractTopReactions(_:)`
  - `getAtomContainerSet(originMol:finalMol:reactionScheme:)`

## 7. Identifier and Property Services

### 7.1 Identifier service

- `CDKMoleculeIdentifiers`
- `CDKMoleculeIdentifierService`
  - `compute(for:smilesFlavor:isoSmilesFlavor:)`
  - `unavailableText(from:)`

### 7.2 Property service

- `CDKMolecularProperties`
- `CDKRuleOfFiveResult`
- `CDKRuleOfFiveDescriptor`
- `CDKMoleculePropertyService`

### 7.3 Low-level descriptors

- `CDKMolecularFormulaDescriptor`
- `CDKMolecularWeightDescriptor`
- `CDKExactMassDescriptor`
- `CDKHeavyAtomCountDescriptor`
- `CDKHBondDonorCountDescriptor`
- `CDKHBondAcceptorCountDescriptor`
- `CDKRotatableBondsCountDescriptor`
- `CDKRingCountDescriptor`
- `CDKXLogPDescriptor`
- `CDKMannholdLogPDescriptor`
- `CDKTPSADescriptor`
- `CDKVABCDescriptor`

### 7.4 Fingerprints, Similarity, and Substructure Search

- `CDKCircularFingerprinter`
  - `calculate(_:)`
  - `bitFingerprint(for:)`
  - `countFingerprint(for:)`
- `CDKCircularFingerprintClass`
- `CDKCircularFingerprintFeature`
- `CDKBitFingerprint`
- `CDKCountFingerprint`
- `CDKFingerprintSimilarity`
  - `tanimoto(_:_:)`
  - `countTanimotoMethod1(_:_:)`
  - `countTanimotoMethod2(_:_:)`
  - `dice(_:_:)`
  - `cosine(_:_:)`
- `CDKSubstructurePattern`
  - `matches(_:)`
  - `firstMatch(in:)`
  - `matchAll(in:)`
- `CDKSubstructureSearch`
  - `contains(query:in:options:)`
  - `firstMatch(query:in:options:)`
  - `matches(query:target:options:)`
- `CDKSubstructureSearchOptions`
- `CDKSubstructureMatch`
- `Molecule.containsSubstructure(_:options:)`
- `Molecule.substructureMatches(of:options:)`

## 8. Recommended Entry Points

For most host applications, the smallest useful public surface is:

- `CDKFileImporter`
- `Depiction2DGenerator`
- `CDKDepictionGenerator`
- `CDKMetalDepictionSceneBuilder`
- `CDKMetalReactionDepictionSceneBuilder`
- `CDKMoleculeIdentifierService`
- `CDKMoleculePropertyService`
- `CDKCircularFingerprinter`
- `CDKSubstructurePattern`
- `CDKFileExporter`

That set covers the common parse, layout, inspect, depict, and export loop
without forcing host code to bind to every lower-level reader or writer.

## R-group enumeration (1.4.35)

Native `CDKRGroupQuery.getAllConfigurations(maximumConfigurations:)` and
`enumerateConfigurations(maximumConfigurations:_:)` implement CDK 2.14.1 R-group
configuration semantics (unchanged from 2.13) without a Java dependency. See the [API, limits and
Java parity evidence](RGROUP_ENUMERATION.md). Repeat-unit expansion and family-aware search
remain separate capabilities.
