# Java CDK isomeric SMILES reference

`JavaStereoReference.sdf` holds 80 molfiles from ChEBI release 252 with drawn
wedge or hash bonds. Each record carries its ChEBI ID, the ChEBI Standard
InChIKey and the isomeric SMILES that Java CDK 2.14.1 writes for it.

The molfiles were sampled from the 116,385 ChEBI 252 V2000 structures that
have at least one wedge or hash bond: every fifth such structure, then, from
the first 6,000 of those, a seeded random draw per drawing feature (`Feature`
field: wedges to explicit hydrogen, alkene geometry together with wedges,
hashes only, charged atoms, sulfur, phosphorus, small and large structures).
Single-component records for which the ChEBI InChIKey, the molfile, the Java
SMILES and this package's SMILES all give the same Standard InChIKey were
kept, ten per feature.

The Java SMILES were generated with `MDLV2000Reader` and
`new SmilesGenerator(SmiFlavor.Isomeric)` from the Maven Central
`cdk-*-2.14.1.jar` artifacts (`cdk-smiles` SHA-256
`7c6a15548438ad958166346b06f09feddd34073b54ac90b744c8dac324eb6541`,
`cdk-ctab` `8d528d6e6a1897492573f96d2f635ce98391a78e560491ac68930f6e6340c7d7`)
with Beam 1.4 on OpenJDK 17. No Java runtime is needed to run the tests.

The tests compare Standard InChIKeys, not SMILES text: atom order and ring
numbering may differ from Java while the encoded stereochemistry must not.

ChEBI data is available under the Creative Commons Attribution 4.0
International license (CC BY 4.0). Hastings J. et al., ChEBI in 2016: Improved
services and an expanding collection of metabolites. Nucleic Acids Res. 2016,
44, D1214–D1219. https://www.ebi.ac.uk/chebi/
