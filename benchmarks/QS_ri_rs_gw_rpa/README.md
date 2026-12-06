# RI-RS GW and RPA with k-points for small cells

## Description

These benchmarks run periodic G0W0 band structures and RPA correlation energies with the real-space
resolution of the identity (RI-RS) in small unit cells with dense k-point meshes. They need
`&AUTO_RI` for the RI basis and optimise the RI-RS grid.

## Benchmark Requirements

CP2K needs to be compiled with libint support (`-D__LIBINT`).

## Description of Input Files

- [`GW_MoS2_monolayer_aug-SZ2_k16.inp`](GW_MoS2_monolayer_aug-SZ2_k16.inp): G0W0@PBE+SOC band
  structure of a MoS₂ monolayer, aug-SZV-MOLOPT-GTH-tier-2, 16x16x1 k-points
- [`GW_Si_aug-SZ2_k8.inp`](GW_Si_aug-SZ2_k8.inp): G0W0@PBE+SOC band structure of bulk Si,
  aug-SZV-MOLOPT-GTH-tier-2, 8x8x8 k-points
- [`RPA_Si_ccGRB-T_k6.inp`](RPA_Si_ccGRB-T_k6.inp): RPA@PBE correlation energy of bulk Si,
  ccGRB-T-q4, 6x6x6 k-points

## Results on Noctua 2, PC2 Paderborn

AMD EPYC 7763, 4 MPI ranks x 8 OpenMP threads (32 cores).

| Input File                    | Runtime [s] | Result                         |
| ----------------------------- | ----------: | ------------------------------ |
| GW_MoS2_monolayer_aug-SZ2_k16 |         136 | G0W0+SOC band gap 2.361 eV     |
| GW_Si_aug-SZ2_k8              |          77 | G0W0+SOC indirect gap 1.086 eV |
| RPA_Si_ccGRB-T_k6             |          64 | E_c = -10.637 eV               |

Inputs, outputs and further cases: <https://github.com/JWilhelm/CP2K_RI-RS_kpoint_benchmarks>
