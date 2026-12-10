# Changelog

All notable changes to this project are documented in this file.

The format is based on Keep a Changelog and this project follows Semantic Versioning.

## 1.4.74

- The CIF reader holds up against damaged and hostile files. Numbers that are
  not finite or far outside any crystal are treated as missing, formal charges
  are bounded, a pile of atoms in one spot is left unbonded instead of being
  searched pair by pair, and the bond-order search stays within a 512 KB
  thread stack.
- `CIFUntrustedInputTests` reads 1,200 seeded mutations of crystal, coordinate
  and chemical-component files and a set of hostile shapes on a small stack.
- All 798 tests pass on macOS and all 797 portable tests pass on ARM64 Ubuntu.

## 1.4.73

- `CDKCIFReader` reads Crystallographic Information Files with the extensions
  `cif`, `mcif` and `mmcif`, one molecule per data block:
  - Small-molecule CIF: fractional or Cartesian atom sites, standard
    uncertainties, and the first group of each disorder assembly. When the
    asymmetric unit holds part of a molecule, the listed symmetry operations
    complete it. A solid whose bonds run through the crystal shows one unit
    cell instead, up to 400 atoms.
  - mmCIF coordinate files: the first model and the first alternative
    position of each residue, with formal charges.
  - mmCIF chemical components: atoms, bond orders, aromatic bonds as a Kekulé
    structure, charges, and ideal coordinates in preference to model
    coordinates.
- Coordinate-only structures get their bonds from interatomic distances with
  covalent radii for the whole periodic table. Bond orders come from the
  file's `_chem_comp_bond` records, from the standard amino acids and
  nucleotides, or from the local geometry; formal charges are derived only
  when the structure locates its hydrogens. Alkali and heavy alkaline-earth
  ions stay unbonded.
- `CDKCIFWriter` and `CDKFileExportFormat.cif` write molecules as mmCIF
  chemical components, which keep bond orders and charges.
- `CDKFileImporter` reads the three extensions and recognizes CIF text without
  an extension.
- Not read: space groups given by name only, without their symmetry
  operations; further models and alternative positions; `_struct_conn`
  records.
- All 796 tests pass on macOS and all 795 portable tests pass on ARM64 Ubuntu.

## 1.4.72

- 2D layout honours stored cis/trans configurations of ring double bonds that a
  ring-system layout draws wrongly. It first folds part of the ring system
  across two hinge atoms (every bond keeps its length), and otherwise moves a
  squeezed alkene carbon to the centroid of its three neighbors; a change is
  kept only when it fixes configurations without breaking others or crowding
  atoms. CHEBI:197951, a Z double bond in a bridged 10-membered ring, now
  exports to molfile, V3000 and SDF; the writers refused it before. Java CDK
  2.14.1 lays such macrocycles out from templates; this reaches the same
  configurations without a template library, with a shorter bond in the
  repaired case.
- On 1,311 ChEBI 252 InChIs, 1,285 round-trip their InChIKey through all six
  connection-table formats (1.4.71: 1,279).
- All 779 tests pass on macOS and all 778 portable tests pass on ARM64 Ubuntu.

## 1.4.71

- Structures rebuilt from a Standard InChI take their bond orders, hydrogens
  and charges from the reference library's reconstruction for every InChI, as
  Java CDK's `InChIToStructure` does. The layer parser's own Kekulé and
  mobile-hydrogen assignment was used for InChIs without stereo layers and gave
  other structures for many heteroaromatic systems (thiophenes, furans, uracils,
  imidazoles, pyrimidines) and salts. On a sample of 1,311 ChEBI 252 InChIs, the
  share that round-trips its InChIKey through molfile, V3000, SDF, SMILES,
  CXSMILES and CML rose from 797 to 1,279, with no structure that passed before
  failing now.
- V3000 export of a generated layout keeps its alkenes unspecified, as V2000
  export does. The writer's root-structure copy dropped the generated-layout
  flag, so the layout's accidental geometry was written as cis/trans.
- `InChIRebuildRoundTripTests` covers 35 ChEBI InChIs across six formats and
  the V3000 case.
- All 778 tests pass on macOS and all 777 portable tests pass on ARM64 Ubuntu.

## 1.4.70

- Molfiles that list the same bond twice no longer trap while reading alkene
  geometry; such double bonds and the tetrahedral centers next to them stay
  unspecified. The regression came with 1.4.68's CDK-style geometry reading
  and was found by fuzzing a ChEBI molfile.
- All 776 tests pass on macOS and all 775 portable tests pass on ARM64 Ubuntu.

## 1.4.69

- SMILES lone-pair stereocenters such as `C[S@](=O)CC` and `C[P@](F)Cl` keep
  their configuration: the lone pair takes the place an implicit hydrogen would
  (OpenSMILES), for N, P, S, As, Se and Te. 1.4.68 wrote these centers without
  `@`/`@@`, and no earlier release gave them stereo in their InChI.
- All 775 tests pass on macOS and all 774 portable tests pass on ARM64 Ubuntu.

## 1.4.68

- Write isomeric SMILES `@`/`@@` from drawn wedges and hashes, read as Java CDK
  2.14.1's `StereoElementFactory2D` reads them, including ring centers, centers
  with explicit hydrogen atoms and hashes whose wide end is at the center.
  Stored configurations (SMILES, InChI, CML, 0D CTfile parity) are now written
  for the neighbor order of the written SMILES; they used to be copied
  unchanged and were inverted whenever that order differed. Bracket atoms state
  their hydrogen count from CDK's MDL valence model; organic atoms with a stated
  default count are written without brackets. CXSMILES no longer emits a
  tetrahedral center's ligand order as `LO`.
- New public `CDKTetrahedralStereoPerception` and `CDKTetrahedralStereo` give
  the tetrahedral configurations of a structure with an ordered ligand list.
- InChI from molfiles that have cis/trans geometry keeps their wedge-defined
  tetrahedral stereo; it was dropped on that path. In SMILES input, atoms next
  to explicit `[H]` atoms keep their implicit hydrogens; a structure is treated
  as hydrogen-complete only when every heavy atom states its count or has a
  hydrogen atom neighbor, as name-translation CML does.
- Molfile alkene geometry uses CDK's 0.1 determinant threshold, so nearly
  linear drawings stay unspecified. Atom parity in 2D molfiles no longer defines
  stereo; drawings are read from their wedges, as in CDK and InChI.
- Structures rebuilt from a Standard InChI take their ordered tetrahedral
  neighbors from the reference library, and `assignWedgeHashFromChiralCenters`
  places wedges that read back as each stored configuration, preferring bonds
  that decide it clearly. InChI-rebuilt stereo now survives molfile, CML and
  SMILES export.
- Build the SMILES parser's atoms outside its nested closures: AddressSanitizer
  builds crashed the compiler with "Incomplete scavenging after 2nd pass".
- `SmilesTetrahedralStereoTests` compares 80 wedged ChEBI 252 molfiles with Java
  CDK 2.14.1's isomeric SMILES and 24 ChEBI InChIs across six formats. Two CML
  reader tests expected opposite wedges for parities that Java CDK reads as the
  cis isomer; they now check that the wedges encode the stored configuration.
  See `Documentation/CDK_COMPARISON.md` for the corpus results and remaining
  differences.
- All 774 tests pass on macOS and all 773 portable tests pass on ARM64 Ubuntu.

## 1.4.67

- Restore hydrogen-complete InChI input for structures built atom by atom (CML
  parity, stored alkene geometry, generated layouts) that list hydrogens
  explicitly. 1.4.66 let the InChI library add hydrogens to their radical
  centers, which changed the identifiers of radicals such as methyl and propyl.
  Molfiles with only some explicit hydrogens keep the 1.4.66 fix: they no longer
  carry ring cis/trans geometry and so use the molfile InChI path.
- All 767 tests pass on macOS (two load-sensitive deadline tests re-run alone)
  and all 766 portable tests pass on ARM64 Ubuntu.

## 1.4.66

- Set Java CDK 2.14.1 (`cdk-2.14.1`) as the package's upstream reference in the
  documentation, notices and test-suite port metadata. Generated Java reference
  datasets keep their `cdk-2.13` provenance until they are regenerated.
- Write SMILES `/` and `\` marks from the stored cis/trans configuration. Edits
  that move or remove a carrier bond, and alkenes read from molfiles, now keep
  their configuration; depiction wedges are no longer written as `/` or `\`.
  Conjugated and ring-closure carriers are solved together, and a configuration
  that cannot be written consistently is omitted rather than inverted.
- SMARTS `[r0]` matches atoms outside rings (cdk/cdk #1317, #1322).
- Right-justify PDB element symbols in columns 77-78 (cdk/cdk #1367).
- Add regressions for the upstream layout-congestion (#1335) and
  contracted-group alignment (#1301) fixes; this package needed no change.
- Generate Standard InChI with implicit hydrogens on every heavy atom when a
  structure has only some explicit hydrogen atoms, as in many ChEBI molfiles;
  such structures previously lost most of their hydrogens. (Partly reverted in
  1.4.67 for structures built atom by atom.)
- Do not assign cis/trans geometry to double bonds in rings of fewer than eight
  atoms when reading molfiles; this kept wedge stereo out of the InChI.
- Bound 2D layout cost for very large components: bond-flip refinement is
  skipped above 256 atoms and the pairwise relaxation passes have a fixed
  budget. A 4,000-atom branched chain previously never finished.
- Make the longest-chain and ring-perception layout searches iterative, so long
  chains and ring chains no longer overflow small secondary-thread stacks.
- Reject InChI formulas and isotope layers above the InChI limit of 32,766
  atoms, bound every number parsed from an InChI, clamp atom ranges before
  iterating, and accept only ASCII digits; damaged identifiers can no longer
  trap, hang or exhaust memory.
- Reject molfile bonds when the counts line declares no atoms instead of
  trapping.
- All 767 tests pass on macOS and all 766 portable tests pass on ARM64 Ubuntu.
- Move the Java reference datasets to 2.14.1 provenance after the official
  2.13 and 2.14.1 jars produced identical output for every dataset input.
- Document the 2.14.1 adoption status and out-of-scope upstream changes in
  `Documentation/CDK_COMPARISON.md`.

## 1.4.65

- Declare `Sendable` on the public value types that were missing it, including
  `CDKReaction`, `CDKMolecularProperties`, `CDKRuleOfFiveResult`,
  `CDKMoleculeIdentifiers`, the reaction set, list and scheme hierarchy,
  `CDKInChIStatus`, `ChemError`, the MDL V3000 scaffold records, the SDF and
  file-export option types and the Metal depiction scene. Consumers can pass
  these values across concurrency domains without unchecked wrappers.
- No behavior changes.
- All 750 tests pass on macOS and all 749 portable tests pass on ARM64 Ubuntu.

## 1.4.64

- Publish the vendored IUPAC InChI 1.07.5 C library as the `IUPACInChI` library
  product, with `iupac_inchi_api.h` exposing the official InChI and IXA API, so
  dependent packages can share this copy instead of vendoring their own.
- The InChI sources and the zero-initialized input buffers are unchanged.
- All 750 tests pass on macOS and all 749 portable tests pass on ARM64 Ubuntu.

## 1.4.63

- Draw resolved acyclic E/Z double bonds with the recorded 2D geometry.
- Preserve SMILES directional metadata while displaying adjacent single bonds as ordinary lines.
- Add Java CDK 2.13 references for chiral pairs, E/Z, crowded labels, and stereo reactions.
- All 750 tests pass on macOS and all 749 portable tests pass on ARM64 Ubuntu.

## 1.4.62

- Match all seven Java CDK 2.13 automatic reaction arrow shapes, including
  filled notched heads, filled equilibrium half-heads, and open retro arrows.
- Add filled polygons to depiction scenes and verify emitted vertices,
  stroke widths, and viewport transforms against the Java SVG reference.
- All 746 tests pass on macOS and all 745 portable tests pass on ARM64 Ubuntu.

## 1.4.61

- Share Core Text label geometry for placement, bond clipping, drawing, and
  vector export on Apple platforms.
- Strengthen compact fitted bonds while preserving clear parallel and stereo
  strokes. Extend the Java CDK 2.13 reference with fitted ink and bond metrics.
- All 746 tests pass on macOS and all 745 portable tests pass on ARM64 Ubuntu.

## 1.4.60

- Keep reaction plus signs clear of neighboring isotope labels at narrow sizes.

## 1.4.59

- Qualify reaction zoom, isotope labels, and all seven automatic arrow directions
  against Java CDK 2.13.

## 1.4.58

- Unfold V3000 continuations without inserting a separator into split fields.
  This preserves attribute names and values when a writer wraps them mid-token.
- All 740 tests pass on macOS and Ubuntu.

## 1.4.57

- Preserve CTfile V3000 S-group `CLASS` and repeated `SAP` records, including
  different labels at the same attachment atom and optional leaving atoms.
- Select V3000 automatically for SDF records carrying these fields. Remap
  attachment atoms when copying or combining CTfile and reaction components.
- All 740 tests pass on macOS and Ubuntu.

## 1.4.56

- Add a separate bounded unfinished-SMILES preview API with explicit complete,
  incomplete, invalid, unsupported and limited states. Never invent missing atoms
  or ring closures; clear stereo on partial graphs and propagate cancellation.
- Keep ordinary parsing strict and reject malformed branches, repeated bonds,
  dangling fragment separators and self/duplicate ring bonds. Correct one legacy
  depiction fixture's branch syntax without changing its intended molecule.
- All 739 tests pass on macOS and Ubuntu. See
  [the preview contract](Documentation/SMILES_PREVIEW.md) for limits and usage.

## 1.4.55

- Preserve full floating-point precision for CML reaction participant coefficients,
  independently of coordinate formatting. Cover fractional, tiny and large values
  for all three participant roles. All 732 tests pass on macOS and Ubuntu.

## 1.4.54

- Add optional above/below-arrow presentation for reaction agents, independent of
  chemical role and SMILES identity; older participant JSON remains readable.
- Preserve placement using a namespaced CML participant extension and preserve
  participant coefficients. Reject invalid coefficients and unsupported positions.
- Share both-lane geometry between depiction and hit testing, retaining participant
  indices and highlights. Default documents retain their above-arrow behavior.
- All 731 tests pass on macOS and Ubuntu, including placement, legacy decoding,
  shared CML molecule references and transformed selection checks.

## 1.4.53

- Add portable `CDKMCS` with immutable configuration, explicit maximum proof,
  retained-mapping limits, cooperative cancellation and bounded best-so-far results.
- Implement connected/non-induced common graphs, disconnected minimum bonds per
  fragment, complete relevant rings, configurable/query predicates and ordered
  tetrahedral/alkene stereo with relative groups.
- Qualify 35 selected upstream numerical fixtures, 512 independent small-graph
  oracle comparisons and bounded larger searches. All 725 tests pass on macOS
  and Ubuntu. See `Documentation/MCS.md` for scalability and parity boundaries.

## 1.4.52

- Add a shared, immutable isotope service with 3,171 BODR 10 records aligned to
  CDK 2.14.1, retaining upstream precision, provenance and the data license.
- Calculate explicit isotope masses from physical data instead of mass numbers;
  cover rare-element exact/average masses without substituting one for the other.
- Add validated throwing mass descriptors. Existing nonthrowing APIs return NaN
  for unavailable mass; Rule-of-Five evaluation remains partial in that case.
- Classify real elements independently of natural-mass availability in CML and
  InChI. Keep CTfile isotope-reference numbers separate.
- Qualification: 709 tests on macOS and Linux. See `Documentation/ISOTOPES.md` for
  dataset scope, measured lookup cost and remaining boundaries.

## 1.4.51

- Decode defined InChI alkene stereo through the bundled reference C library,
  with ordered carriers and explicit-hydrogen normalization; retain unknown
  stereo and invalidate source-identifier caches after stereo edits.
- Preserve tetrahedral parity through CTfile atom permutations. Write defined
  acyclic E/Z using validated geometry, read 2D alkene geometry, and prevent
  generated coordinates from assigning previously unspecified stereo.
- Preserve explicit unknown bonds in CML using the documented
  `other`/`cdk:unknownStereo` extension; this extension requires reader support.
- Reject inconsistent cyclic/degenerate alkene export rather than silently
  changing the configuration. Extended InChI geometries remain unsupported.
- Validate with ordered-graph and direct reference-identifier checks independent
  of the source cache, alongside the complete macOS and Linux suites.

## 1.4.50 — 2026-11-13

- Adopt CDK 2.14 TPSA corrections for sulfur/phosphorus ring fragments and
  double-bonded phosphorus, and the dedicated CTfile isotope-offset table.
- Apply reaction CXSMILES racemic/stereogroup metadata to participant atoms,
  regenerate stereo output indices, and remap carriers when grouping fragments.
- Adopt CDK 2.14.1 nested-abbreviation visibility rules; rendering remains
  nonmutating and honors expansion and partial highlights.
- All 696 package tests pass on macOS and Ubuntu; changed Swift sources pass
  strict formatting lint. Additional 2.14 parity work remains documented.

## 1.4.49 — 2026-11-13

- Retain CML drawing coordinates alongside their generated-coordinate provenance
  using an additive `cdk:coordinatesAreGenerated` scalar. This supersedes 1.4.48's
  omission of synthetic coordinates, preserving manually arranged layouts while
  retaining unspecified-stereo semantics in this reader.
- Verify original and generated coordinate values and provenance in both molecule
  and reaction round trips. All 691 tests pass on macOS and Ubuntu; strict
  changed-source lint passes.

## 1.4.48 — 2026-11-13

- Preserve ordered tetrahedral atom parity and cis/trans double-bond references
  in molecule and reaction CML, including participants with external atom IDs.
- Preserve reversed wedge/hatch endpoints; reject malformed explicit stereo
  references instead of silently interpreting incomplete metadata.
- Omit synthetic depiction coordinates from CML so an unspecified alkene does
  not acquire stereochemistry from an automatically generated drawing. Original
  coordinates remain exported. Readers regenerate a display layout when needed.
- Add identity-based tests for enantiomers, alkenes, adjacent stereocenters,
  unspecified stereo, reordered arrays, reaction participants and malformed input.
  All 690 tests pass on macOS and Ubuntu; strict changed-source lint passes.

## 1.4.47 — 2026-11-13

- Separate CX metadata values, lexical layer decoding, metadata application and
  R-group graph assembly without changing public APIs or chemistry semantics.
- Give Metal scene values, preparation caching, fitting metrics and bond drawing
  primitives focused internal owners. Per-render geometry remains outside the
  shared preparation cache; existing cache locking and eviction are preserved.
- Add transactional malformed-layer and viewport/cache-isolation regressions.
  The full 686-test suite passes on macOS and Ubuntu. This is an internal
  organization change; it adds no chemical format or enumeration capabilities.

## 1.4.46 — 2026-11-13

- Preserve circular fingerprint stereochemistry under atom renumbering and bond
  reordering by using ordered stereo carriers, as in upstream CDK. Persisted
  circular fingerprint caches must be rebuilt when adopting this change.
- Preserve explicit geometric stereo references when parsing directional SMILES,
  including graph-only parsing, so Standard InChI retains the double-bond layer.
  Finite matching accepts consistent explicit-plus-directional metadata and
  rejects contradictions.
- Add reproducible chemistry invariants: nine structures across eight seeded
  graph permutations, isomeric SMILES and Codable round trips, and distinct
  tetrahedral/alkene stereoisomers. Full validation: 683 tests pass on macOS and
  Ubuntu. This bounded corpus does not imply complete upstream chemistry parity.

The carrier ordering follows
[upstream CircularFingerprinter](https://github.com/cdk/cdk/blob/main/descriptor/fingerprint/src/main/java/org/openscience/cdk/fingerprint/CircularFingerprinter.java).

## 1.4.45 — 2026-11-02

- Preserve whether coordinates were generated when encoding and decoding a
  molecule. This provenance prevents synthesized depiction geometry from being
  mistaken for source stereochemistry after persistence. Legacy payloads retain
  their unspecified provenance.

## 1.4.44 — 2026-11-02

- Add lexical alternative-local definitions with shadowing, cycle checks and
  declaration-scope resolution; retain occurrence rules, dependencies and exclusions.
- Expand explicit unsubstituted acyclic saturated C1–C6 alkyl/alkoxy classes with
  all constitutional attachment isomers and conservative bounds.
- Explain compiled alternatives through source-choice evidence, including nested
  selections, generated fragments and omission decisions.
- Read legacy definition drafts and write extended schema-2 drafts with an
  older-reader review gate; reject unknown schemas and unsupported class ranges.
- Qualify 677 tests on macOS and Ubuntu, including independent InChI identities.

## 1.4.43 — 2026-11-02

- Include the parser-factory overload omitted from the 1.4.42 tag because of a
  case-sensitive Git path mismatch. Use 1.4.43; 1.4.42 cannot compile.

## 1.4.42 — 2026-11-02 (superseded; incomplete tag)

- Expose optional graph-only parsing through the SMILES record reader and parser
  factory. Batch search can avoid depiction generation while retaining titles,
  explicit coordinates, stereochemistry, and CX family definitions. The default
  still generates coordinates.

## 1.4.41 — 2026-11-02

- Add bounded molecular SMARTS parsing, composable atom/bond query expressions,
  anchored recursion, and substructure/whole-graph matching with conservative outcomes.
- Resolve single- and double-ended positional variation directly during matching,
  with shared budgets, complete choice backtracking and witness mappings.
- Add square-planar, trigonal-bipyramidal and octahedral stereo query classes,
  relative tetrahedral groups, partial coordination conversions and a Codable
  target/stereo sidecar. Document the supported subset and remaining extensions.
- Preserve explicit single bonds between aromatic atoms and handle TH1/TH2
  correctly. Reject unsupported stereo classes in the ordinary molecule reader
  instead of interpreting them as tetrahedral; the query reader retains SP/TB/OH.

## 1.4.40 — 2026-11-02

- Support zero-length repeat omission with edge validation and finite counts up
  to 1,000, retaining configuration, atom and cancellation limits.
- Expand reviewed M2S evidence to ten executable and six explicitly unresolved
  annotations, with full InChI witness and stereo checks.
- Add optional graph-only SMILES parsing; explicit CX coordinates remain intact,
  while the default continues to generate depictions. Definition compilation
  uses graph-only parsing to avoid unnecessary layout work.
- Make finite definitions equatable and reject blank provenance/labels.

## 1.4.39 — 2026-11-02

- Preserve RGfile attachment-point (`M  APO`) records for real atoms and explicit
  dummy atoms, including first/second attachments supplied on `CDKRGroup` itself.
  Previously, writing and reopening a family could disconnect substituents or
  leave unresolved dummy atoms. Added whole-compound membership regressions for
  dummy, distinct two-point and shared two-point attachments.

## [Unreleased]

## [1.4.38] - 2026-11-02

### Changed

- Separate atom, bond, shared chemistry types and depiction entry points from the
  molecule model. Split structure-diagram generation into graph analysis and
  focused layout stages without changing public APIs or chemistry behavior.
- Normalize maintained Swift source and tests with the checked-in formatter;
  full strict Swift lint passes. Preserve the official native sources unchanged.

### Added

- Add bounded finite family overlap, containment, equivalence and disjointness,
  with shared budgets, witnesses/counterexamples and original atom provenance.
- Add reviewed finite definition sidecars, nested choices, explicit exclusions,
  scaffold OR/ABS stereo, neutral imine stereo and explicit dummy position variation.
- Retain the 103 M2S annotations and qualify five finite interpretations; unknown
  source conditions, mixtures and ambiguous attachment semantics remain unresolved.
- Check expanded and retained atom limits before allocation and preserve omission
  and repeated-atom provenance.

- Add finite `CDKMarkushMatcher` membership with match/no-match/unresolved results,
  concrete witnesses, atom mappings, traversal completeness and cooperative bounds.
- Support numeric variables beyond R32 and explicit named-pseudoatom resolution;
  retain the R0-R32 boundary for RGfile output.
- Add focused tetrahedral/alkene, REST_H, repeat, variable-label and malformed-input
  regressions. Correct CX fragment ligand-ID remapping and preserve atom properties.
- Make package checks and documentation fully standalone, remove host-checkout
  assumptions, and derive reference-import output paths from the package location.
- Remove the development Java reference harness and Maven configuration; retain
  attributed reference data without a Java source or runtime dependency.

- Added additional 3D atom color palettes for host renderers: Okabe-Ito,
  Viridis, Cividis, Magma, Inferno, Plasma, ColorBrewer Set2/Dark2,
  CARTO Safe/Vivid, and Matplotlib Tab10/Tab20.
- Added `CDK3DRepresentationMode` with a space-filling/CPK representation that
  uses van der Waals atom radii and omits bond cylinders.

## [1.4.37] - 2026-11-01

- Use project-neutral terminology in the Markush regression documentation.
- Documentation-only update; runtime code and tests are unchanged from 1.4.36.

## [1.4.36] - 2026-11-01

- Add bounded scaffold repeat/link-node expansion combined with R-group enumeration,
  including streaming, cancellation, output/atom limits and explicit unresolved errors.
- Correct CX LN neighbor-index interpretation; retain the earlier colon/bond-index variant.
- Parse CX LOG, record rule provenance, and preserve alternatives, attachments and
  conditions in supported flat-family CXSMILES output. Reject unsafe exports.
- Preserve named wildcard provenance; all 103 M2S regression backbones are classified
  as variable, including 12 cases previously exposed as specified compounds.
- Verify nine distinct molecules from the original ring/repeat/R1 example and all
  twelve identities in the assessment's RGfile-to-CX round trip.
- Full macOS/Linux suites: 613 tests each, two existing skips, zero failures.

## [1.4.35] - 2026-11-01

### Added

- Native CDK 2.13 R-group configuration enumeration with occurrence rules,
  positional assignments, dependencies, ordered attachments, REST_H and hydrogen
  handling, deterministic streaming, cancellation and configurable output limits.
- Java-derived regression fixtures and independently generated graph/REST_H
  histogram references covering 17,866 configurations. Repeat units and nested
  definitions report unsupported features instead of losing their semantics.

### Fixed

- Avoid overflow and invalid ranges in R-group occurrence matching.
- Preserve atom properties and stereo ligand references when flattening R-group
  definitions for round trips.

## [1.4.34] - 2026-10-11

### Fixed

- Reconstruct neutral sulfur oxo bonds from InChI connectivity and hydrogen
  assignments using compatible sulfur valences. Sulfuric/sulfurous acid and
  sulfoxides retain their formulas through CML serialization; sulfides retain
  divalent sulfur. The bundled RInChI esterification agent remains H2O4S.
- Regression checks include uncached native InChI regeneration and the full
  RInChI → CML reaction round trip.

## [1.4.32] - 2026-09-14

### Fixed

- Preserve reaction and participant display names in CML even when the name is
  also used as the generated identifier.
- Keep distinct participants with colliding identifiers separate while retaining
  references to identical molecules shared across reaction lists and schemes.
- Verified with 598 tests on macOS and Linux (two existing skips on each).

## [1.4.31] - 2026-09-14

### Fixed

- Reject reaction-level CXSMILES annotations and unprojected molecular variation,
  link-node, R-group, and Sgroup data instead of silently omitting their chemistry
  from ChemDraw exports.

## [1.4.30] - 2026-09-14

### Added

- Native Swift CDX and CDXML export for 2D molecules and reactions, with binary
  Data APIs, Unicode titles, stereo, multi-page layout, and reaction atom maps.
- Explicit unsupported-feature errors and independent Indigo read-back tooling;
  no additional runtime dependency.

### Fixed

- Preserve SMILES neighbor encounter order, including ring-closure positions and
  virtual hydrogen ligands, for parity-correct ChemDraw wedges. Mark generated
  SMILES coordinates so unspecified double bonds remain unspecified on export.

## [1.4.29] - 2026-09-05

### Fixed

- Replaced the VABC descriptor's exhaustive simple-cycle fallback with
  shortest-path-tree cycle candidates and independent minimum-basis selection.
  Dense or fused ring systems no longer enumerate every cycle up to 24 atoms,
  avoiding runaway CPU and memory use during molecular property calculation.
- Verified basis rank, total length, connectivity, macrocycles, and explicit
  hydrogen exclusion, including all 1,024 five-atom graphs and a 70-atom
  disconnected stress graph. Existing VABC reference values remain unchanged.

## [1.4.27] - 2026-08-22

### Added

- Promoted the maintained upstream parity baseline to CDK 2.13, including
  CXSMILES coordinate bonds, MDL V2000/V3000 reacting-center metadata,
  R0/partial R-group handling, small-ring queries, fixed-H AuxInfo numbering,
  and coordinate-bonded sandwich-ring layout.
- Added CDK 2.13 regression coverage for adjacent stereocenters, double-bond
  hydrogen suppression, degenerate double-bond geometry, and heavy-atom counts
  that exclude pseudo atoms.

## [1.4.26] - 2026-08-15

### Fixed

- Preserved explicit MDL V2000 atom valence fields even when they equal the
  element's default valence, preventing hydrogen changes after metal
  disconnection during Standard and Fixed-H InChI generation.

## [1.4.23] - 2026-08-11

### Changed

- Declared `CDKSwiftNativePort` as an explicitly dynamic SwiftPM library product
  so host applications do not absorb the package implementation into their
  executables.

## [1.4.12] - 2026-06-14

### Added

- Added a CDK-style 3D renderer model and Metal-ready 3D scene extraction for
  molecule atom spheres and bond cylinders.

## [1.4.7] - 2026-06-09

### Fixed

- Aligned reaction agent depiction with Java CDK behavior by placing agents in
  the lane directly above the reaction arrow instead of a separate canvas-wide
  top band.

## [1.4.6] - 2026-06-09

### Fixed

- Preserved CML atom parity when generating native InChI identifiers through the
  official libinchi bridge.

## [1.4.5] - 2026-06-01

### Fixed

- Applied a shared structural scale across reaction participants so reactants,
  agents, and products preserve consistent bond lengths and aromatic ring sizes
  within one reaction depiction.

## [1.4.4] - 2026-05-31

### Fixed

- Converted large vendored InChI line buffers from tentative common symbols to
  explicit zero-initialized storage so Apple linkers no longer emit
  `__DATA,__common` alignment warnings in downstream app targets.

## [1.4.3] - 2026-05-31

### Changed

- Removed the package-owned Swift InChI generator fallback and Swift InChIKey
  codec from the runtime path. InChI and component InChIKey generation now go
  through the vendored official IUPAC libinchi bridge.
- Routed RInChI long-key component InChIKey derivation through the official
  libinchi bridge while keeping the RInChI-specific short/web hash algorithm in
  native Swift.

### Fixed

- Preserved two-letter element symbols that are not present in the package's
  descriptor mass table when passing structures to libinchi, fixing reference
  isotope cases such as dysprosium.

## [1.4.2] - 2026-05-30

### Added

- Vendored the official IUPAC InChI `v1.07.5` C sources as a native
  SwiftPM C target (`IUPACInChI`) and routed default InChI/InChIKey
  generation through that in-process library.

### Changed

- Tightened native InChI generation for simple alcohol and carboxylic-acid
  cases so ethanol and acetic acid now produce exact official InChI/InChIKey
  smoke-test outputs.

## [1.4.1] - 2026-05-30

### Fixed

- Fixed acyclic alkene 2D layout so substituted open-chain alkenes keep a more
  conventional zig-zag depiction.

## [1.4.0] - 2026-05-29

### Added

- Native reaction hierarchy parity coverage for reaction sets, reaction lists,
  reaction schemes, CML hierarchy round-trips, RXN V2000/V3000, RDF, and
  reaction SMILES workflows.
- Native `RInChI` support for generation, decomposition,
  `RInChI`-to-reaction reconstruction, `RAuxInfo`, and long/short/web
  `RInChIKey` derivation.
- Official InChI reference parity fixtures and an opt-in strict release gate
  for the maintained native Swift InChI surface.
- Native InChIKey derivation aligned with the official major/minor block split.

### Changed

- Adopted Swift tools 6.0, Swift 6 language mode, and `macOS 15+` as the
  declared Apple deployment baseline.
- Improved molecule and reaction depiction geometry for stereo wedges, ring
  stereo, explicit hydrogens, hidden-carbon defaults, reaction packing, and
  trigonal carbonate branches.
- Refined CML, reaction, and InChI round-tripping so source metadata and
  hierarchy information survive maintained import/export workflows more
  consistently.
- Kept generated reaction gap reports out of source control while preserving
  committed parity inventories used by the test suite.

## [1.3.0] - 2026-03-28

### Added

- Linux Swift Package Manager support for the headless chemistry core, including
  cross-platform geometry compatibility, conditional platform imports, and
  Linux verification coverage.
- RGFile import/export support with round-trip-focused tests.
- A dedicated Linux integration guide with runnable SwiftPM executable examples.

### Changed

- Refined rendering and label-clipping fallbacks so the depiction and
  scene-generation paths behave consistently on Linux as well as Apple
  platforms.
- Updated the GitHub-facing documentation set to present the package as a
  standalone cross-platform release, including Linux installation guidance and
  upstream CDK attribution/citations.
- Strengthened package-boundary checks to keep package-source scanning robust on
  Linux and to preserve the standalone-package contract.

## [1.2.0] - 2026-03-14

### Added

- Expanded CDK 2.12-style CXSMILES support, including highlights, richer
  Sgroups, ligand ordering, and Markush/link-node handling across parsing,
  layout, SVG, and scene-generation paths.
- V2000/V3000/SDF parity work for import/export, including round-trip-focused
  coverage and V3000 `HILITE` support.
- CML molecule and reaction import/export support aligned with the current
  package model and tested for round-trip workflows.
- Rendering support for non-Markush Sgroups, query atoms/bonds, and additional
  highlight styles backed by the newer format support.
- A package-boundary test that verifies the host Xcode project links the
  `CDKSwiftNativePort` package product instead of compiling package source files
  directly.

### Changed

- Refreshed the GitHub-facing documentation set (`README.md`,
  `Documentation/API.md`, `Documentation/INTEGRATION.md`,
  `Documentation/ARCHITECTURE.md`, `Documentation/CDK_COMPARISON.md`,
  `Documentation/MACOS.md`, `PUBLISHING.md`) to reflect the current public API
  surface, host-boundary contract, and macOS integration model.
- Updated attribution notes to reflect CDK `2.12` as the current parity target
  for supported workflows.

## [1.1.1] - 2026-03-09

### Changed

- Updated installation snippets in `README.md` and `Documentation/INTEGRATION.md` to reference the current package release line.
- Refined `PUBLISHING.md` to use a reusable `VERSION` variable in release commands and to document `1.1.1` as the current consumer pin target.

### Notes

- This is a documentation-only follow-up release to keep published guidance aligned with the latest tag.

## [1.1.0] - 2026-03-04

### Added

- Reaction model value types (`CDKReactionRole`, `CDKReactionParticipant`) and participant-preserving reaction parsing across SMILES/RXN/RDF workflows.
- Metal reaction depiction scene builder and participant hit-testing API for host-side interaction (`CDKMetalReactionDepictionSceneBuilder`).
- Extended importer coverage and tests for reaction parsing edge cases, stoichiometry handling, and RXN/RDF participant metadata.
- Additional rendering test coverage for aromatic display and reaction visualization consistency.
- New documentation set for GitHub publishing:
  - `Documentation/INTEGRATION.md`
  - `Documentation/CDK_COMPARISON.md`
  - `Documentation/MACOS.md`

### Changed

- Updated public documentation (`README.md`, `Documentation/API.md`, `Documentation/ARCHITECTURE.md`) to reflect the current API surface and package boundary contract.
- Strengthened package boundary guard tests to catch host-app coupling markers and accidental workspace-level chemistry leakage.
- Refined rendering/layout internals and label clipping behavior used by SVG and Metal scene outputs.
- Updated installation and publishing references to the canonical GitHub repository URL.

### Notes

- Package boundary policy remains enforced by tests (`PackageBoundaryTests`) to keep CDK-derived code app-agnostic.

## [1.0.0] - 2026-02-19

### Added

- Unified import/export dispatch APIs (`CDKFileImporter`, `CDKFileExporter`) across MDL, SMILES, InChI, MOL2, PDB, XYZ, CML, RXN, RDF, SVG.
- CDK-derived layout/depiction pipeline, including scene generation and style controls.
- Native Swift InChI parse/generate path and InChIKey generation service.
- Molecular property service and descriptor set including XLogP and Rule-of-Five helpers.
- Expanded CDK parity-oriented test suite and metadata tests.
- Package boundary guard tests to prevent app-level coupling from entering package sources.
- Release documentation set (`Documentation/API.md`, `CONTRIBUTING.md`, `SECURITY.md`).

### Changed

- Removed package source coupling to app-specific identifiers and app-branded defaults.
- Replaced app-scoped content-type identifiers in package IO metadata with package-neutral/common identifiers.
- Cleaned renderer dependency surface by removing `AppKit` import from package rendering implementation.

### Notes

- This package contains CDK-derived functionality and remains licensed under LGPL-2.1-or-later.
