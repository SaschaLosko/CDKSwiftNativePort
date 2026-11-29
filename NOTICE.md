# NOTICE

`CDKSwiftNativePort` includes code derived from and inspired by the
Chemistry Development Kit (CDK), developed by the CDK project contributors.

Upstream project:
- https://github.com/cdk/cdk

Reference target used for parity work in this port:
- CDK 2.14.1 (`cdk-2.14.1`, commit `4253aa225f474a2a5b26ad9ed3ecf73262355693`)

Earlier parity work used, and the Java reference datasets were first generated with:
- CDK 2.13 (`cdk-2.13`, commit `3bc6efe84119e5da0d00804bd4cf5f3bdd9c3d6d`)

`CDKSwiftNativePort` also vendors the official IUPAC InChI source distribution
as the `IUPACInChI` SwiftPM C target.

Upstream project:
- https://github.com/IUPAC-InChI/InChI

Vendored source:
- IUPAC InChI `v1.07.5`
- Git commit `11a87982bb518f57ac013f0b258c283655e1ea1d`
- License copy: `Sources/IUPACInChI/LICENSE-IUPAC-InChI.txt`
- External contributor notice: `Sources/IUPACInChI/External-contributors-IUPAC-InChI.txt`

Test fixtures under `Tests/CDKSwiftNativePortTests/Smiles/JavaStereoReference`
contain molfiles from ChEBI (https://www.ebi.ac.uk/chebi/), available under the
Creative Commons Attribution 4.0 International license.

`CDKSwiftNativePort` includes compact color tables for optional 3D atom-color
palettes used by host renderers.

Palette sources:
- Jmol-style and CPK atom palettes are compatibility palettes used by CDK-like
  3D renderers.
- Okabe-Ito palette values are the widely used color-vision-deficiency-friendly
  palette described by Masataka Okabe and Kei Ito; this package uses the
  MIT-licensed `okabe-ito-py` value ordering.
- Viridis, Cividis, Magma, Inferno, Plasma, Matplotlib Tab10, and Matplotlib
  Tab20 palette values are from the Matplotlib project / BIDS colormap work.
- ColorBrewer Set2 and Dark2 palette values are from ColorBrewer.
- CARTO Safe and Vivid palette values are from CartoDB CARTOColors.

Reference citations:

- Willighagen et al. (2017), The Chemistry Development Kit (CDK) v2.0:
  atom typing, depiction, molecular formulas, and substructure searching.
  DOI: [10.1186/s13321-017-0220-4](https://doi.org/10.1186/s13321-017-0220-4)
- May and Steinbeck (2014), Efficient ring perception for the Chemistry
  Development Kit. DOI: [10.1186/1758-2946-6-3](https://doi.org/10.1186/1758-2946-6-3)
- Steinbeck et al. (2006), Recent Developments of the Chemistry Development
  Kit (CDK) - An Open-Source Java Library for Chemo- and Bioinformatics.
  DOI: [10.2174/138161206777585274](https://doi.org/10.2174/138161206777585274)
- Steinbeck et al. (2003), The Chemistry Development Kit (CDK): An
  Open-Source Java Library for Chemo- and Bioinformatics.
  DOI: [10.1021/ci025584y](https://doi.org/10.1021/ci025584y)

Licensing:
- This repository is distributed under LGPL-2.1-or-later (`LICENSE`).
- The vendored IUPAC InChI source files are distributed under the MIT license
  terms preserved in `Sources/IUPACInChI/LICENSE-IUPAC-InChI.txt`.
- Okabe-Ito palette values used here are available through MIT-licensed
  implementations; preserve the upstream MIT notice when redistributing source
  tables derived from that implementation.
- Matplotlib palette values are commercially usable under Matplotlib's
  permissive license terms, and the BIDS colormap tables are published as CC0.
- ColorBrewer palette values are commercially usable under Apache-2.0.
- CARTOColors palette values are commercially usable under CC-BY-4.0; preserve
  attribution when redistributing or presenting these palettes.
- When redistributing binaries or modified source, ensure LGPL obligations
  (including notice and source availability requirements) are satisfied.

Molecular query and coordination-stereo work follows CDK 2.14.1 (ported from 2.13):
- VarAttachFilter: Copyright (c) 2025 NextMove Software Ltd.
- Expr: Copyright (c) 2018 NextMove Software.
- QueryStereoFilter: Copyright (c) 2013 EMBL-EBI / John May; 2018 John Mayfield.
- SquarePlanar, TrigonalBipyramidal and Octahedral permutation data and conversions:
  Copyright (c) 2017 John Mayfield. LGPL-2.1-or-later.
- `query-stereo-permutations.json` retains numerical carrier-ordering reference
  data from those classes at the pinned upstream revision. No upstream source
  runtime is required by the package or tests. See `Documentation/QUERY_MATCHING.md`.

R-group enumeration and its upstream regression fixtures derive from CDK 2.13
(the upstream R-group code is behaviorally unchanged in 2.14.1):
- Copyright (C) 2010 Mark Rijnbeek <mark_rynbeek@users.sf.net>.
- Copyright (C) 2026 John Mayfield (explicit attachment-point support).
- Licensed LGPL-2.1-or-later. The notices in `RGroupEnumeration.swift` and its
  regression tests apply to the upstream-derived portions and fixtures.

M2S regression backbones (103 records) are derived from MarkushGrapher-2-Datasets,
revision e90868cdd3b62f1fe175d9ede9e0c65485c4a96c, by Tim Strohmeyer, Lucas Morin,
Gerhard Ingmar Meijer, Valery Weber, Ahmed Nassar and Peter W. J. Staar.
Licensed CC BY 4.0. See the source link, licence and extraction notice in
`Tests/CDKSwiftNativePortTests/MDL/RGroupEnumerationFixtures/M2S-ATTRIBUTION.md`.
