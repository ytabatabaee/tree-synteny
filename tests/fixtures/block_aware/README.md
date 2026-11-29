# Saved reconciliation intervals

These are unchanged named PSL rows from the archived Palaeognathae direct-edge
audit in TreeSynteny history. They are small fixtures for testing the handling
of saved paired coordinates.

- `anc3_chr1026.psl` contains the two records for `PalaeognathaeAnc3.bin06.000717`
  from the Anc3 to Anc2 audit. The query is `PalaeognathaeAnc3refChr1026:882818-924711`.
  Its 96 components include competing order on the target axis.
- `chromosome_switch.psl` contains the two records for `GCF_028389875.1.bin02.000292`
  from the GCF_028389875.1 to Anc2 audit. Its nine reverse-oriented components
  map to two target chromosomes.

The copy test uses the repository's supplied parent-run examples, which name
two synthetic copies independently of their alignment components.
