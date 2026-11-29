# Comparison With Original CDK

This document compares `CDKSwiftNativePort` with upstream Java CDK.

Upstream reference: <https://github.com/cdk/cdk>

`CDKSwiftNativePort` includes code derived from and inspired by the Chemistry
Development Kit (CDK). The current parity target for the supported surface in
this package is CDK `2.14.1` (`cdk-2.14.1`, commit
`4253aa225f474a2a5b26ad9ed3ecf73262355693`). Earlier
qualification used CDK `2.13` (`cdk-2.13`, commit
`3bc6efe84119e5da0d00804bd4cf5f3bdd9c3d6d`); the 2.14.1 adoption status and
remaining differences are listed in [CDK 2.14.1 reference status](#cdk-2141-reference-status).

## CDK 2.14.1 reference status

CDK 2.14.1 (released 2026-11-10) is CDK 2.14 plus the abbreviation rendering fix
[#1379](https://github.com/cdk/cdk/pull/1379). This section was assessed on
2026-11-28 from the upstream release notes and the `cdk-2.13...cdk-2.14.1` diff,
and checked against this package with behavior probes. It does not establish
complete 2.14.1 parity. The Java reference datasets (reaction corpus, depiction
references and R-group enumeration comparison) were rerun with the official
`cdk-2.14.1.jar` and `cdk-2.13.jar` release assets; both produce identical output,
so the datasets now carry 2.14.1 provenance.

### Adopted

| Upstream change | Package release |
| --- | --- |
| TPSA sulfur/phosphorus rows ([#1347](https://github.com/cdk/cdk/pull/1347), [#1364](https://github.com/cdk/cdk/pull/1364)), CTfile isotope offsets ([#1350](https://github.com/cdk/cdk/pull/1350)), reaction stereogroups ([#1369](https://github.com/cdk/cdk/pull/1369)), nested abbreviations ([#1379](https://github.com/cdk/cdk/pull/1379)) | 1.4.50 |
| 0D molfile parity ([#1340](https://github.com/cdk/cdk/pull/1340)), unknown InChI alkene parity ([#1370](https://github.com/cdk/cdk/pull/1370)) | 1.4.51 |
| Isotope data and API ([#1343](https://github.com/cdk/cdk/pull/1343), [#1344](https://github.com/cdk/cdk/pull/1344), [#1345](https://github.com/cdk/cdk/pull/1345), [#1368](https://github.com/cdk/cdk/pull/1368)) | 1.4.52 |
| MCS API ([#1314](https://github.com/cdk/cdk/pull/1314), [#1323](https://github.com/cdk/cdk/pull/1323)) | 1.4.53 |
| Agents below the arrow ([#1357](https://github.com/cdk/cdk/pull/1357)) | 1.4.54 |
| Relaxed reader mode, as a display-only preview API | `SMILES_PREVIEW.md` |
| MDL valence is set only when the file specifies it ([#1338](https://github.com/cdk/cdk/pull/1338), reader side) | already matched |
| SMARTS ring value 0 matches chain atoms ([#1317](https://github.com/cdk/cdk/pull/1317), [#1322](https://github.com/cdk/cdk/pull/1322)) | Unreleased |
| PDB element symbols right-justified in columns 77-78 ([#1367](https://github.com/cdk/cdk/pull/1367)) | Unreleased |
| Cis/trans configuration kept when a carrier bond changes ([#1337](https://github.com/cdk/cdk/pull/1337)); SMILES output now derives `/` and `\` from the stored configuration | Unreleased |

### Checked, no change needed

- Layout congestion ([#1335](https://github.com/cdk/cdk/pull/1335)): the upstream
  regression molecule lays out with no atom pair closer than a quarter bond length.
- Contracted-group alignment ([#1301](https://github.com/cdk/cdk/pull/1301)):
  hidden abbreviation atoms are removed before label placement, so alignment
  already uses only visible neighbors.

Both are covered by regression tests in `CDK214CorrectionTests`.

### Unaffected by design

These upstream bugs have no counterpart here. Regression tests can still be
ported from them:

- CXSMILES stereo-group indices ([#1336](https://github.com/cdk/cdk/pull/1336)):
  the generator writes atoms in input order.
- Count Tanimoto trailing bins ([#1325](https://github.com/cdk/cdk/pull/1325)):
  sparse dictionary implementation.
- Smallest-ring sizes in fused, spiro and bounded searches
  ([#1326](https://github.com/cdk/cdk/pull/1326),
  [#1333](https://github.com/cdk/cdk/pull/1333)) and SMARTS OR with an always-true
  operand ([#1316](https://github.com/cdk/cdk/pull/1316)).
- Java object-model changes: the `HIDDEN` flag, `QueryAtomContainer.create`
  mutation, VF adjacency cache ([#1321](https://github.com/cdk/cdk/pull/1321)),
  identity-hash path skipping ([#1332](https://github.com/cdk/cdk/pull/1332)),
  cached-pattern alignment ([#1327](https://github.com/cdk/cdk/pull/1327)),
  and null-safety cleanups.

### Outside the supported surface

These are not ported. They would be new features rather than parity fixes:
atom-pair, extended and substructure-count fingerprints
([#1305](https://github.com/cdk/cdk/pull/1305), [#1328](https://github.com/cdk/cdk/pull/1328),
[#1330](https://github.com/cdk/cdk/pull/1330), [#1331](https://github.com/cdk/cdk/pull/1331));
ALOGP, bond-count, FMF and small-ring descriptors
([#1356](https://github.com/cdk/cdk/pull/1356), [#1359](https://github.com/cdk/cdk/pull/1359),
[#1360](https://github.com/cdk/cdk/pull/1360), [#1363](https://github.com/cdk/cdk/pull/1363));
the RDKit atropisomer extension ([#1366](https://github.com/cdk/cdk/pull/1366));
SMARTS ring-size ranges and the `Z` primitive; the MDL option to write default
valences; and 3D `AtomTools` ([#1355](https://github.com/cdk/cdk/pull/1355)).

## Selected CDK 2.14.1 adoption

Release 1.4.53 adds the portable MCS contract and selected behavior corresponding
to #1323: bounded exact reference traversal, distinct completion/mapping limits,
query predicates, relevant rings, stereo and disconnected common-edge matching.
See [MCS.md](MCS.md) for defaults, evidence, upstream differences and scaling limits.
It adds no dependency on a native MCS engine and does not change existing search APIs.


Release 1.4.52 adds the shared isotope dataset/service corresponding to upstream
#1343/#1344/#1345 and separates element recognition from natural-mass availability
(the concern in #1368). Explicit isotope mass, natural average and major-isotope
mass are distinct. Unsupported physical data is reported, not approximated by
mass number or another mass convention. Dataset provenance, measured lookup cost,
legacy NaN behavior and the validated throwing APIs are documented in
[ISOTOPES.md](ISOTOPES.md).

Version 1.4.50 adopts the TPSA fixes ([#1347](https://github.com/cdk/cdk/pull/1347),
[#1364](https://github.com/cdk/cdk/pull/1364)), CTfile isotope offsets
([#1350](https://github.com/cdk/cdk/pull/1350)), reaction stereogroups
([#1369](https://github.com/cdk/cdk/pull/1369)), and nested-abbreviation visibility
([#1379](https://github.com/cdk/cdk/pull/1379)). Attributed Swift regressions cover
the affected chemistry, group ordering, expansion, highlighting and source
nonmutation. This incremental adoption does not establish complete 2.14.1 parity.
Remaining stereo and reaction-presentation changes are separate milestones.

## CDK Reference Citations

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

For the full attribution and redistribution notice, see [`../NOTICE.md`](../NOTICE.md).

## Scope Summary

- **Original CDK** is a broad Java chemistry toolkit with a large module set.
- **CDKSwiftNativePort** is a Swift-native port that focuses on the workflows
  needed by native Apple hosts: parsing, layout, depiction, identifiers,
  descriptors, and major file formats.

That does not mean every CDK module is ported.

## Side-by-Side Overview

| Area | Original CDK (Java) | CDKSwiftNativePort (Swift) |
|---|---|---|
| Runtime | JVM | Native Swift |
| Core model | interface-heavy `IAtomContainer` ecosystem | Swift value types (`Molecule`, `Atom`, `Bond`) |
| API style | Java OO interfaces and factories | Swift-first facades plus lower-level readers/writers |
| SMILES | mature parser/generator stack | SMILES, reaction SMILES, CXSMILES |
| MDL | V2000, V3000, SDF, RXN, RDF | same major formats with round-trip coverage |
| CML | broad molecule/reaction support | molecule and reaction CML support |
| Layout | structure diagram generator | `Depiction2DGenerator` |
| Rendering | CDK depiction infrastructure | SVG plus renderer-neutral scene generation |
| Descriptors | extensive descriptor set | focused descriptor/property set used by hosts |
| Host integration | not applicable | explicitly excludes app/extension implementation |

## Areas With Strong Current Coverage

- molecule and reaction model types
- SMILES and reaction SMILES parsing/generation
- CXSMILES layers used by CDK 2.14.1-backed host workflows:
  - atom labels and atom values
  - coordinates
  - radicals
  - enhanced stereo metadata
  - fragment grouping
  - `ha:` / `hb:` highlights
  - ligand ordering
  - coordinate bonds (`C:`)
  - Markush `RG:` and link-node `LN:`
  - polymer/data/generic/positional-variation Sgroups
- MDL Molfile V2000 import/export
- MDL Molfile V3000 import/export, including `HILITE`
- MDL V2000/V3000 reacting-center status round-trips
- R0/bare-R Markush roots and partial R-group definitions
- SDF import/export with SD data fields and mixed V2000/V3000 records
- RXN and RDF support
- CML molecule and reaction support
- InChI integration
- Universal-SMILES AuxInfo numbering with mixed fixed-H `/F:` components
- official-reference InChI parity harness for a curated upstream InChI CI corpus
- CDK-derived 2D layout
- small-ring-size queries and coordinate-bonded sandwich-ring layout
- circular ECFP/FCFP fingerprints, count/folded bit fingerprints, and
  Tanimoto/Dice/Cosine similarity helpers
- molecule-vs-molecule substructure matching over the Swift `Molecule` graph
- depiction support for:
  - aromatic display modes
  - Markush legends
  - Sgroup brackets and labels
  - query atoms and query bonds
  - highlight rendering modes

## Intentional Differences

- The API is Swift-first instead of mirroring CDK’s Java interfaces.
- The package emphasizes a small set of façade APIs rather than exposing every
  internal implementation detail as a first-class integration surface.
- Rendering output is package-owned as SVG or neutral scene data, not as a Java
  renderer object graph.
- Host concerns such as Quick Look, Spotlight, document state, and app UI stay
  outside the package.

## macOS-Oriented Differences

Compared with upstream CDK, this port adds host-facing concerns that are useful
for native Apple apps:

- coordinated file access via `CDKFileAccess`
- renderer-neutral scene generation for host Metal/Core Graphics pipelines
- package boundaries that make reuse from app extensions practical

Those are integration conveniences around the chemistry core, not attempts to
reproduce the original Java runtime model.

## Remaining Scope Limits

The following CDK areas are still outside the package’s current parity target:

- the remaining SMARTS module surface beyond the supported molecular query subset
  (reaction/component grouping, extended stereo and vendor primitives); see
  [molecular query matching](QUERY_MATCHING.md) for the implemented expressions,
  direct variable attachments and coordination stereo
- non-circular fingerprint families such as MACCS, PubChem, shortest-path, and
  atom-pairs fingerprints
- force-field and 3D generation workflows
- the broader long tail of CDK QSAR descriptors
- every configurable reader/writer mode from upstream CDK

Reaction CML now has native Swift hierarchy types for sets, lists, schemes,
and list entries, and the reader/writer preserve branching and step grouping
through hierarchy round-trips instead of collapsing everything to flat reaction
arrays. The package now also exposes native reaction, reaction-set, and
reaction-scheme manipulator layers for counts, reversal, mapped-object lookup,
inline reaction-to-molecule conversion, atom-property propagation, basic atom
configuration helpers, and topology/path extraction, plus RXN V2000
strict/relaxed counts-line behavior, RXN V3000 parsing/writing, and
multi-record reaction SMILES set import. That maintained reaction
model/IO/manipulator surface is now tracked by a zero-gap strict parity gate in
[`REACTION_PARITY.md`](REACTION_PARITY.md).

What remains outside that reaction parity claim is a different layer of CDK:

- the `base/reaction` reaction-engine, mechanism, and reaction-type modules

`RInChI` is no longer outside the maintained Swift surface. The package now
includes a native `RInChI` implementation plus a vendored upstream-derived
reference gate documented in [`RINCHI_PARITY.md`](RINCHI_PARITY.md).

## Parity Tracking

Parity-oriented metadata lives under:

- `Tests/CDKSwiftNativePortTests/**/port_metadata.json`

Those metadata files link the current Swift test surface back to the upstream
CDK 2.13 tests that informed the port.

For InChI specifically, reference-grade work is tracked separately in
[`INCHI_REFERENCE_GRADE.md`](INCHI_REFERENCE_GRADE.md). The runtime remains
Swift native, but the package now vendors an official InChI reference corpus
and uses it as a parity oracle.

Reaction hierarchy and reaction IO parity are tracked separately in
[`REACTION_PARITY.md`](REACTION_PARITY.md). That harness vendors an
upstream-derived reaction corpus and keeps a committed known-gap inventory plus
an opt-in strict parity gate for reaction CML, RXN V2000/V3000, RDF, reaction
SMILES, and the maintained reaction manipulator surface.

## R-group enumeration (1.4.35)

Native `CDKRGroupQuery.getAllConfigurations(maximumConfigurations:)` and
`enumerateConfigurations(maximumConfigurations:_:)` implement CDK 2.14.1 R-group
configuration semantics (unchanged from 2.13) without a Java dependency. See the [API, limits and
Java parity evidence](RGROUP_ENUMERATION.md). Repeat-unit expansion and family-aware search
remain separate capabilities.

### CML stereochemistry (1.4.49)

Molecule and reaction CML now write/read ordered `atomParity` and `bondStereo`
references and preserve wedge/hatch endpoint direction. Drawing coordinates and their generated-coordinate provenance are retained.
An additive `cdk:coordinatesAreGenerated` scalar prevents this reader from
treating synthetic layout as evidence of specified stereo. Other readers may
ignore this extension; the standard atom-parity and bond-stereo records remain
the interoperable representation of specified tetrahedral and alkene stereo.
The bounded regression corpus covers tetrahedral and alkene stereo, including
unspecified controls; this does not assert parity for every CML stereo class.
The encoding follows the [CML molecular convention](https://www.xml-cml.org/convention/molecular).

### Tetrahedral stereo from drawings (1.4.68)

`CDKTetrahedralStereoPerception` reads tetrahedral configurations as CDK
2.14.1's `StereoElementFactory2D` does: wedges and hashes whose narrow end is
at a candidate center (the element, charge, valence and hydrogen rules of
`Stereocenters.supportedType`, without the symmetry check), the signed volume
of the unit bond vectors with their elevations, and a hashed wedge whose wide
end is at the center when no other wedge points from it. Drawings with their
own 2D coordinates are read from their wedges; structures with generated
coordinates use their stored configuration and ligand order (SMILES, InChI,
CML and 0D CTfile parity). The SMILES writer, the atom-by-atom InChI path and
CXSMILES stereo groups use this one view, and `@`/`@@` are written for the
neighbor order of the written SMILES. Bracket atoms state their hydrogen
count from CDK's `MDLValence` model.

Molfile double bonds take their geometry with CDK's 0.1 determinant
threshold, so nearly linear drawings stay unspecified. Atom parity in a 2D
molfile no longer defines stereo. Structures rebuilt from an InChI take their
ordered tetrahedral neighbors from the reference library and get wedges that
read back as the stored configuration.

`SmilesTetrahedralStereoTests` compares 80 wedged ChEBI 252 molfiles with the
isomeric SMILES of Java CDK 2.14.1 by Standard InChIKey. On every fifth wedged
ChEBI 252 V2000 structure (23,277), the first 4,000 gave: molfile InChIKey equal
to ChEBI's for 3,994, this package's SMILES equal to the molfile for 3,982 and
Java's for 3,975, and the two SMILES equal for 3,991. Known differences:

- CDK ignores a center whose atom parity is 3 (either); this package keeps the
  wedges, as InChI does, so its SMILES can be more specific than Java's.
- Bridgehead nitrogen centers use a three-ring-bond test without CDK's fused-
  bond exclusion. Neither writer encodes the nitrogen stereo InChI perceives
  in some quinolizidines.
- Extended tetrahedral (allene) and atropisomeric stereo are not read from
  drawings.
- CTfile export still rejects cis/trans layouts it cannot reconcile in rings,
  and multi-component InChIs with metal centers do not rebuild reliably.
- Since 1.4.71, InChI-rebuilt structures take bond orders, hydrogens and
  charges from the reference library, as Java CDK's `InChIToStructure` does.

### Additional 2.14 stereo regression work (1.4.51)

The #1340/#1370 regression themes are covered by `CDK214StereoTests`:
CTfile output-order parity, zero-coordinate E/Z, unknown alkene stereo, mixed
tetrahedral/alkene configurations, and InChI ordered-carrier decoding. Tests
regenerate identities through the reference C implementation without the source
cache. This is selected coverage, not full upstream stereo parity. CTfile export
rejects inconsistent cyclic/degenerate E/Z layouts; InChI extended geometries and
additional isotope-H layouts are not promoted as supported. CML unknown bonds
use `bondStereo` value `other` with `dictRef="cdk:unknownStereo"`, following the
[extension mechanism](https://www.xml-cml.org/convention/molecular#12.3).

## Selected 2.14 reaction presentation adoption (1.4.54)

`CDKReactionParticipant.arrowPosition` adds optional `.above`/`.below` agent
presentation inspired by upstream #1357. Nil retains the default above lane.
Chemical roles, graphs and reaction SMILES are independent of this preference.
The scene builder shares lane geometry with participant hit testing and highlights.
CML persists the preference on the participant as `cdk:arrowPosition` in
`http://cdk.sourceforge.net/dict/cdk/`; this is a documented package extension,
not a claim that other CML readers understand it. Participant JSON also preserves
it and decodes older documents without the optional field. RXN/RDF and reaction
SMILES do not preserve this presentation metadata; use a supported drawing codec
or this CML extension when placement matters. Explicit drawing coordinates remain
the responsibility of the consuming drawing codec.
