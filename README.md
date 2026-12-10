# CDKSwiftNativePort

`CDKSwiftNativePort` is a Swift-native chemistry package that keeps
CDK-derived parsing, layout, depiction, identifiers, descriptors, and file I/O
inside a reusable package boundary.

GitHub repository: <https://github.com/SaschaLosko/CDKSwiftNativePort>

## Overview

This package exists for two reasons:

- keep all CDK-derived chemistry logic out of the host app
- expose a Swift-first chemistry API that can be reused from Apple apps,
  command-line tools, and Swift on Linux

The package is self-contained. Its build and tests require no host application,
app checkout, Java source, JVM, bundle identifiers, or app session logic.

## Feature Set

### Maximum common substructure

- portable exact reference search with complete/limited/cancelled outcomes
- connected or disconnected common-edge scoring, complete relevant rings
- ordered tetrahedral/alkene stereo, relative groups and query predicates
- retained mapping limits kept separate from proof of the maximum

See [MCS API, evidence and scalability boundaries](Documentation/MCS.md).


### Molecular queries

- molecular SMARTS expressions, Boolean predicates and anchored recursive queries
- direct positional-variation matching, including variable choices at both bond ends
- tetrahedral, geometric, square-planar, trigonal-bipyramidal and octahedral query stereo
- conservative match/no-match/unresolved results with mappings and shared resource bounds

See [query APIs, reference evidence and remaining boundaries](Documentation/QUERY_MATCHING.md).

### Finite Markush members

- bounded two-ended repeat/link-node expansion combined with R-group enumeration
- [finite compound-to-family membership](Documentation/MARKUSH_MATCHING.md)
  with three verdicts, witnesses, explicit label mappings and stereo constraints
- CXSMILES LOG and family-preserving CX output for supported flat definitions
- unresolved-variable detection, including named pseudoatoms
- [API, supported scope and regression evidence](Documentation/RGROUP_ENUMERATION.md)

### Core chemistry model

- `Molecule`, `Atom`, `Bond`, `MoleculeSgroup`
- `CDKReaction`, `CDKReactionParticipant`, `CDKReactionDirection`
- optional above/below agent placement, with CML and JSON persistence
- stereochemistry, atom maps, aliases, attachment points
- query atoms and query bonds
- SDF-style data fields and Sgroup metadata

### SMILES and CXSMILES

- SMILES parsing and generation
- reaction SMILES parsing and generation
- native reaction hierarchy types for sets, lists, schemes, and lossless list entries
- native reaction manipulator utilities for counts, reversal, inline conversion,
  mapped-object lookup, and set-level queries
- CXSMILES parsing for:
  - atom labels and atom values
  - 2D and 3D coordinates
  - radicals
  - enhanced stereo metadata
  - fragment grouping
  - highlight layers (`ha:` / `hb:`)
  - ligand ordering
  - polymer, data, generic, and positional-variation Sgroups
  - Markush `RG:` and link-node `LN:` handling

### Layout and depiction

- CDK-derived 2D coordinate generation via `Depiction2DGenerator`
- SVG depiction via `CDKDepictionGenerator`
- renderer-neutral scene generation for host Metal/Core Graphics pipelines:
  - `CDKMetalDepictionSceneBuilder`
  - `CDKMetalReactionDepictionSceneBuilder`
- depiction coverage includes:
  - aromatic circle mode
  - Markush legends and link-node annotations
  - non-Markush Sgroup brackets
  - query atom and query bond visuals
  - highlight styles: none, colored, glow, glow with white edge

### File formats

Import and export coverage currently includes:

- MDL Molfile V2000
- MDL Molfile V3000
- SDF
- SMILES and CXSMILES
- reaction SMILES
- RInChI text files
- InChI
- MOL2
- PDB
- XYZ
- CIF and mmCIF (crystal structures, coordinate files, chemical components)
- CML molecules
- CML reactions
- RXN V2000 and V3000
- RDF
- SVG depiction export

### Identifiers and descriptors

- SMILES, isomeric SMILES, InChI, InChIKey
- RInChI, RAuxInfo, Long-RInChIKey, Short-RInChIKey, Web-RInChIKey
- formula, molecular weight, exact mass
- heavy atom count, donor/acceptor counts, ring count, rotatable bonds
- XLogP, Mannhold LogP, TPSA, van der Waals volume
- Rule-of-Five summary

## Encapsulation and App Boundary

All CDK-derived implementation lives under `Sources/CDKSwiftNativePort`.

The package owns:

- molecule and reaction models
- reaction hierarchy models (`CDKReactionSet`, `CDKReactionList`, `CDKReactionScheme`) and entry enums
- reaction manipulator helpers (`CDKReactionManipulator`, `CDKReactionSetManipulator`, `CDKReactionSchemeManipulator`)
- readers, writers, parsers, generators
- layout and depiction algorithms
- scene building for host renderers
- identifier and descriptor services

The host app or tool owns:

- window and document behavior
- UI state and toolbar controls
- render loops and view ownership
- Quick Look and Spotlight extension targets
- bundle identifiers, entitlements, and app metadata
- command-line argument parsing and process lifecycle

This boundary is enforced in tests:

- package sources are scanned for forbidden host-coupling imports
- `Package.swift` is checked for external local-package paths
- maintained package files are checked for Java sources or compiled Java artifacts
- host integration tests belong to their consuming projects

## Platform and Release Status

- Swift tools: `6.0`
- Swift language mode: `6`
- Apple deployment targets declared in `Package.swift`:
  - `macOS 15+`
    - Apple silicon (`arm64`) only; Intel `x86_64` compilation is rejected
  - `iOS 13+`
- Linux:
  - builds and runs as a Swift package under Swift on Linux
  - verified on Ubuntu 26.04 LTS with Swift 6.3.2

The package is headless. It does not depend on `AppKit`, `UIKit`, `SwiftUI`,
Quick Look, Spotlight, or host application internals. That makes it suitable for:

- macOS and iOS apps
- helper tools and import/export utilities
- Quick Look and Spotlight-style host integrations on Apple platforms
- Linux command-line tools, batch converters, and service-side workflows

## InChI Status

The package vendors the official IUPAC InChI `v1.07.5` C sources and builds
them as the native `IUPACInChI` SwiftPM C target. Runtime InChI and InChIKey
generation now use that in-process native library. The earlier package-owned
Swift InChI generator and Swift InChIKey codec have been removed from the
runtime path; only a small source-preservation cache remains for unchanged
InChI imports. The official reference parity harness is tracked in
[`Documentation/INCHI_REFERENCE_GRADE.md`](Documentation/INCHI_REFERENCE_GRADE.md).

The `IUPACInChI` library product exposes the same C library to other packages,
so a dependent package can drive the InChI and IXA API directly without
vendoring a second copy. Its module includes `cdk_inchi_bridge.h` and
`iupac_inchi_api.h`, which re-exports the official `inchi_api.h` and adds
`iupac_inchi_implicit_h()` for the `IXA_ATOMID_IMPLICIT_H` constant.

## Reaction Parity Status

Reaction hierarchy and reaction-IO parity now have a committed upstream-derived
reference corpus as well. The vendored reaction fixtures now cover CML
hierarchy cases, RXN V2000 and V3000 resources, strict/relaxed RXN counts-line
behavior, RDF parsing, and reaction SMILES behavior, with zero committed gaps
across the current `22`-case corpus. Native reaction manipulator and
scheme-manipulator coverage is tracked separately through executable upstream
port metadata and direct Swift regression tests. Inventory/gate commands are
documented in
[`Documentation/REACTION_PARITY.md`](Documentation/REACTION_PARITY.md).

## RInChI Status

The package now also includes a native Swift `RInChI` surface for reactions,
including `RInChI` generation, `RAuxInfo`, Long/Short/Web keys,
decomposition, and `RInChI`-to-reaction reconstruction. The RInChI algorithm is
implemented in Swift from the IUPAC RInChI reference design; component InChI
and InChIKey generation is delegated to the vendored official libinchi bridge.
Vendored upstream reference fixtures are exercised through a strict executable
gate documented in
[`Documentation/RINCHI_PARITY.md`](Documentation/RINCHI_PARITY.md).

## Installation

### Xcode

Add the package dependency:

```text
https://github.com/SaschaLosko/CDKSwiftNativePort.git
```

`CDKSwiftNativePort` is deliberately published as a dynamic SwiftPM library.
Applications must embed and sign the resulting library for every supported
platform and preserve the package license and corresponding-source information
in their distribution notices.

### Swift Package Manager

Add the dependency in `Package.swift`:

```swift
dependencies: [
    .package(url: "https://github.com/SaschaLosko/CDKSwiftNativePort.git", from: "1.4.2")
]
```

Then add the product to your target:

```swift
.target(
    name: "MyTarget",
    dependencies: [
        .product(name: "CDKSwiftNativePort", package: "CDKSwiftNativePort")
    ]
)
```

### SwiftPM Executable on Linux

For a Linux command-line tool, use an executable target:

```swift
// Package.swift
// swift-tools-version: 6.0
import PackageDescription

let package = Package(
    name: "ChemCLI",
    dependencies: [
        .package(url: "https://github.com/SaschaLosko/CDKSwiftNativePort.git", from: "1.4.2")
    ],
    targets: [
        .executableTarget(
            name: "ChemCLI",
            dependencies: [
                .product(name: "CDKSwiftNativePort", package: "CDKSwiftNativePort")
            ]
        )
    ]
)
```

## Quick Start

### Parse, Layout, Identify, and Export SVG

This example works in a Swift package on macOS and Linux.

```swift
import Foundation
import CDKSwiftNativePort

let molecules = try CDKFileImporter.readMolecules(
    text: "CC(=O)OC1=CC=CC=C1C(=O)O",
    fileExtension: "smi"
)

guard let molecule = molecules.first else {
    throw NSError(domain: "CDKSwiftNativePort", code: 1, userInfo: [
        NSLocalizedDescriptionKey: "No molecule could be parsed."
    ])
}

let laidOut = Depiction2DGenerator.generate(for: molecule)
let identifiers = CDKMoleculeIdentifierService.compute(for: laidOut)
let properties = CDKMoleculePropertyService.compute(for: laidOut)

let svg = CDKDepictionGenerator.toSVG(
    molecule: laidOut,
    style: RenderStyle(),
    canvasSize: CGSize(width: 1280, height: 840),
    includeBackground: true
)

print(identifiers.smiles)
print(identifiers.inchiKey)
print(properties.formula)
print(svg.prefix(120))
```

### Build a Linux CLI That Writes an SVG File

`Sources/ChemCLI/main.swift`:

```swift
import Foundation
import CDKSwiftNativePort

let args = CommandLine.arguments
guard args.count == 2 else {
    fputs("usage: ChemCLI '<SMILES>'\n", stderr)
    exit(64)
}

let molecules = try CDKFileImporter.readMolecules(text: args[1], fileExtension: "smi")
guard let molecule = molecules.first else {
    fputs("No molecule could be parsed.\n", stderr)
    exit(65)
}

let laidOut = Depiction2DGenerator.generate(for: molecule)
let identifiers = CDKMoleculeIdentifierService.compute(for: laidOut)
let svg = CDKDepictionGenerator.toSVG(
    molecule: laidOut,
    style: RenderStyle(),
    canvasSize: CGSize(width: 960, height: 640),
    includeBackground: true
)

let outputURL = URL(fileURLWithPath: "molecule.svg")
try svg.write(to: outputURL, atomically: true, encoding: .utf8)

print("SMILES:", identifiers.smiles)
print("InChIKey:", identifiers.inchiKey)
print("Wrote:", outputURL.path)
```

Run it with SwiftPM:

```bash
swift build
swift run ChemCLI "CC(=O)OC1=CC=CC=C1C(=O)O"
```

For more detailed Linux examples, including file import/export workflows, see
[`Documentation/LINUX.md`](Documentation/LINUX.md).

### Parse a Markush CXSMILES and Build a Scene

```swift
import Foundation
import CDKSwiftNativePort

let parser = CDKSmilesParserFactory.shared.newSmilesParser(flavor: .cdkDefault)
let molecule = try parser.parseSmiles(
    "C1CNCC(*)C1 |$;;;;;R1$,LN:0:1.3,RG:_R1={OC},{Cl},{C#N}|"
)

let laidOut = Depiction2DGenerator.generate(for: molecule)
let scene = CDKMetalDepictionSceneBuilder.build(
    molecule: laidOut,
    style: RenderStyle(showCarbons: false, showImplicitHydrogens: true),
    canvasRect: CGRect(x: 0, y: 0, width: 960, height: 720),
    zoom: 1.0,
    pan: .zero
)

print(scene.backgroundBoxes.count)
print(scene.labels.count)
```

### Export a Highlighted Molecule as V3000

```swift
import CDKSwiftNativePort

let molecule = try CDKSmilesParserFactory.shared
    .newSmilesParser(flavor: .cdkDefault)
    .parseSmiles("C1NCNC1 |ha:0,1,3,hb:2,4|")

let molV3000 = try CDKFileExporter.write(
    molecule: molecule,
    as: .molV3000
)

print(molV3000)
```

### Read and Export a Reaction as CML

```swift
import CDKSwiftNativePort

let reaction = try CDKFileImporter.readReaction(
    text: "CCO>>CC=O",
    fileExtension: "rsmi"
)

let cml = try CDKFileExporter.write(reaction: reaction, as: .cml)
print(cml.prefix(120))
```

### Read and Export a Reaction as RInChI

```swift
import CDKSwiftNativePort

let reaction = try CDKFileImporter.readReaction(
    text: "RInChI=1.00.1S/C7H13BrN2O2/c1-3-7(8,4-2)5(11)10-6(9)12<>C7H14N2O2/c1-3-5(4-2)6(10)9-7(8)11/d+",
    fileExtension: "rinchi"
)

let rinchi = try CDKFileExporter.write(reaction: reaction, as: .rinchi)
print(rinchi)
```

### Preserve a CML Reaction Scheme Hierarchy

```swift
import CDKSwiftNativePort

let hierarchy = try CDKCMLReactionReader.readHierarchy(text: cmlText)

if case .scheme(let scheme) = hierarchy {
    print(scheme.flattenedReactions.count)
}
```

Step lists now preserve nested scheme/list entries as well, so branching and
step grouping survive `readHierarchy` -> `write(_:)` -> `readHierarchy`
round-trips without being collapsed to flat reaction arrays.

## Documentation

- API reference: [`Documentation/API.md`](Documentation/API.md)
- Integration guide: [`Documentation/INTEGRATION.md`](Documentation/INTEGRATION.md)
- Linux guide: [`Documentation/LINUX.md`](Documentation/LINUX.md)
- Architecture and boundary contract: [`Documentation/ARCHITECTURE.md`](Documentation/ARCHITECTURE.md)
- Comparison with original CDK: [`Documentation/CDK_COMPARISON.md`](Documentation/CDK_COMPARISON.md)
- macOS-specific notes: [`Documentation/MACOS.md`](Documentation/MACOS.md)
- Publishing guide: [`PUBLISHING.md`](PUBLISHING.md)
- Attribution and notice: [`NOTICE.md`](NOTICE.md)
- Changelog: [`CHANGELOG.md`](CHANGELOG.md)

## Release Quality Gate

Package-only:

```bash
swift test
```

Before publishing a GitHub release, run the same package suite on at least one
Linux environment as well. The package has been verified on Ubuntu 26.04 LTS
with Swift 6.3.2.

## Upstream Reference and Attribution

`CDKSwiftNativePort` includes code derived from and inspired by the Chemistry
Development Kit (CDK). The current parity target for the supported workflows in
this package is CDK `2.14.1` (`cdk-2.14.1`, commit
`4253aa225f474a2a5b26ad9ed3ecf73262355693`). Earlier
qualification used CDK `2.13` (`cdk-2.13`, commit
`3bc6efe84119e5da0d00804bd4cf5f3bdd9c3d6d`); the 2.14.1 adoption status and
remaining differences are listed in [CDK_COMPARISON.md](Documentation/CDK_COMPARISON.md#cdk-2141-reference-status).

Upstream project:

- <https://github.com/cdk/cdk>

Reference citations:

- Willighagen et al. (2017), *The Chemistry Development Kit (CDK) v2.0: atom
  typing, depiction, molecular formulas, and substructure searching*.
  DOI: [10.1186/s13321-017-0220-4](https://doi.org/10.1186/s13321-017-0220-4)
- May and Steinbeck (2014), *Efficient ring perception for the Chemistry
  Development Kit*.
  DOI: [10.1186/1758-2946-6-3](https://doi.org/10.1186/1758-2946-6-3)
- Steinbeck et al. (2006), *Recent Developments of the Chemistry Development
  Kit (CDK) - An Open-Source Java Library for Chemo- and Bioinformatics*.
  DOI: [10.2174/138161206777585274](https://doi.org/10.2174/138161206777585274)
- Steinbeck et al. (2003), *The Chemistry Development Kit (CDK): An Open-Source
  Java Library for Chemo- and Bioinformatics*.
  DOI: [10.1021/ci025584y](https://doi.org/10.1021/ci025584y)

For the full upstream attribution and redistribution notice, see
[`NOTICE.md`](NOTICE.md).

## External ChemDraw interchange

CDX and CDXML codecs are supplied by applications through an external format extension.
The package does not distribute a ChemDraw encoder or decoder. Reserved legacy API
entry points throw an unsupported-format error and are excluded from the format catalog.

## R-group enumeration (1.4.35)

Native `CDKRGroupQuery.getAllConfigurations(maximumConfigurations:)` and
`enumerateConfigurations(maximumConfigurations:_:)` implement CDK 2.14.1 R-group
configuration semantics (unchanged from 2.13) without a Java dependency. See the [API, limits and
Java parity evidence](Documentation/RGROUP_ENUMERATION.md). Finite repeat expansion is available through `CDKMarkushEnumerator`; the
[membership API](Documentation/MARKUSH_MATCHING.md) is separate from
ordinary substructure search.
