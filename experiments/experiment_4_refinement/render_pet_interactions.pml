# Local fixed PyMOL script — run from scratch/outputs/
# Uses pdbs/boltz2_pet_dimer_holo_pdbs/ when present, else pdbs/boltz2_holo_pdbs/
bg_color white
set ray_shadows, 0
set dash_gap, 0.2
set dash_width, 2.5
load pdbs/boltz2_holo_pdbs/001_IsPETase.pdb, ref_IsPETase
hide everything, ref_IsPETase
show cartoon, ref_IsPETase and chain A
color gray80, ref_IsPETase and chain A


load pdbs/boltz2_holo_pdbs/petase_n128_T0_8_seq_17.pdb, petase_n128_T0_8_seq_17_2he
align petase_n128_T0_8_seq_17_2he and chain A, ref_IsPETase and chain A
hide everything, petase_n128_T0_8_seq_17_2he
show cartoon, petase_n128_T0_8_seq_17_2he and chain A
color gray85, petase_n128_T0_8_seq_17_2he and chain A
show sticks, petase_n128_T0_8_seq_17_2he and chain B
color yellow, petase_n128_T0_8_seq_17_2he and chain B and elem C
show sticks, petase_n128_T0_8_seq_17_2he and chain A and resi 134+212+180
color tv_red, petase_n128_T0_8_seq_17_2he and chain A and resi 134+212+180 and elem C
show sticks, petase_n128_T0_8_seq_17_2he and chain A and resi 64+135
color orange, petase_n128_T0_8_seq_17_2he and chain A and resi 64+135 and elem C
show sticks, petase_n128_T0_8_seq_17_2he and chain A and resi 133+159
color teal, petase_n128_T0_8_seq_17_2he and chain A and resi 133+159 and elem C
distance d_SH_petase_n128_, petase_n128_T0_8_seq_17_2he and chain A and resi 134 and name OG, petase_n128_T0_8_seq_17_2he and chain A and resi 212 and name NE2
distance d_HD_petase_n128_, petase_n128_T0_8_seq_17_2he and chain A and resi 212 and name ND1, petase_n128_T0_8_seq_17_2he and chain A and resi 180 and name OD1+OD2

load pdbs/boltz2_holo_pdbs/petase_n008_T0_8_seq_39.pdb, petase_n008_T0_8_seq_39_2he
align petase_n008_T0_8_seq_39_2he and chain A, ref_IsPETase and chain A
hide everything, petase_n008_T0_8_seq_39_2he
show cartoon, petase_n008_T0_8_seq_39_2he and chain A
color gray85, petase_n008_T0_8_seq_39_2he and chain A
show sticks, petase_n008_T0_8_seq_39_2he and chain B
color yellow, petase_n008_T0_8_seq_39_2he and chain B and elem C
show sticks, petase_n008_T0_8_seq_39_2he and chain A and resi 131+209+177
color tv_red, petase_n008_T0_8_seq_39_2he and chain A and resi 131+209+177 and elem C
show sticks, petase_n008_T0_8_seq_39_2he and chain A and resi 62+132
color orange, petase_n008_T0_8_seq_39_2he and chain A and resi 62+132 and elem C
show sticks, petase_n008_T0_8_seq_39_2he and chain A and resi 130+156
color teal, petase_n008_T0_8_seq_39_2he and chain A and resi 130+156 and elem C
distance d_SH_petase_n008_, petase_n008_T0_8_seq_39_2he and chain A and resi 131 and name OG, petase_n008_T0_8_seq_39_2he and chain A and resi 209 and name NE2
distance d_HD_petase_n008_, petase_n008_T0_8_seq_39_2he and chain A and resi 209 and name ND1, petase_n008_T0_8_seq_39_2he and chain A and resi 177 and name OD1+OD2

load pdbs/boltz2_holo_pdbs/ablation_thermo_enriched_n064_T0_8_seq_10.pdb, ablation_thermo_enriched_n064_T0_8_seq_10_2he
align ablation_thermo_enriched_n064_T0_8_seq_10_2he and chain A, ref_IsPETase and chain A
hide everything, ablation_thermo_enriched_n064_T0_8_seq_10_2he
show cartoon, ablation_thermo_enriched_n064_T0_8_seq_10_2he and chain A
color gray85, ablation_thermo_enriched_n064_T0_8_seq_10_2he and chain A
show sticks, ablation_thermo_enriched_n064_T0_8_seq_10_2he and chain B
color yellow, ablation_thermo_enriched_n064_T0_8_seq_10_2he and chain B and elem C
show sticks, ablation_thermo_enriched_n064_T0_8_seq_10_2he and chain A and resi 132+210+178
color tv_red, ablation_thermo_enriched_n064_T0_8_seq_10_2he and chain A and resi 132+210+178 and elem C
show sticks, ablation_thermo_enriched_n064_T0_8_seq_10_2he and chain A and resi 64+133
color orange, ablation_thermo_enriched_n064_T0_8_seq_10_2he and chain A and resi 64+133 and elem C
show sticks, ablation_thermo_enriched_n064_T0_8_seq_10_2he and chain A and resi 131+157
color teal, ablation_thermo_enriched_n064_T0_8_seq_10_2he and chain A and resi 131+157 and elem C
distance d_SH_ablation_the, ablation_thermo_enriched_n064_T0_8_seq_10_2he and chain A and resi 132 and name OG, ablation_thermo_enriched_n064_T0_8_seq_10_2he and chain A and resi 210 and name NE2
distance d_HD_ablation_the, ablation_thermo_enriched_n064_T0_8_seq_10_2he and chain A and resi 210 and name ND1, ablation_thermo_enriched_n064_T0_8_seq_10_2he and chain A and resi 178 and name OD1+OD2

load pdbs/boltz2_pet_dimer_holo_pdbs/petase_n008_T0_8_seq_1.pdb, petase_n008_T0_8_seq_1_dimer
align petase_n008_T0_8_seq_1_dimer and chain A, ref_IsPETase and chain A
hide everything, petase_n008_T0_8_seq_1_dimer
show cartoon, petase_n008_T0_8_seq_1_dimer and chain A
color gray85, petase_n008_T0_8_seq_1_dimer and chain A
show sticks, petase_n008_T0_8_seq_1_dimer and chain B
color yellow, petase_n008_T0_8_seq_1_dimer and chain B and elem C
show sticks, petase_n008_T0_8_seq_1_dimer and chain A and resi 129+206+174
color tv_red, petase_n008_T0_8_seq_1_dimer and chain A and resi 129+206+174 and elem C
show sticks, petase_n008_T0_8_seq_1_dimer and chain A and resi 60+130
color orange, petase_n008_T0_8_seq_1_dimer and chain A and resi 60+130 and elem C
show sticks, petase_n008_T0_8_seq_1_dimer and chain A and resi 128+154
color teal, petase_n008_T0_8_seq_1_dimer and chain A and resi 128+154 and elem C
distance d_SH_petase_n008_, petase_n008_T0_8_seq_1_dimer and chain A and resi 129 and name OG, petase_n008_T0_8_seq_1_dimer and chain A and resi 206 and name NE2
distance d_HD_petase_n008_, petase_n008_T0_8_seq_1_dimer and chain A and resi 206 and name ND1, petase_n008_T0_8_seq_1_dimer and chain A and resi 174 and name OD1+OD2

load pdbs/boltz2_holo_pdbs/ablation_uniform_random_n064_T0_8_seq_5.pdb, ablation_uniform_random_n064_T0_8_seq_5_2he
align ablation_uniform_random_n064_T0_8_seq_5_2he and chain A, ref_IsPETase and chain A
hide everything, ablation_uniform_random_n064_T0_8_seq_5_2he
show cartoon, ablation_uniform_random_n064_T0_8_seq_5_2he and chain A
color gray85, ablation_uniform_random_n064_T0_8_seq_5_2he and chain A
show sticks, ablation_uniform_random_n064_T0_8_seq_5_2he and chain B
color yellow, ablation_uniform_random_n064_T0_8_seq_5_2he and chain B and elem C
show sticks, ablation_uniform_random_n064_T0_8_seq_5_2he and chain A and resi 133+211+179
color tv_red, ablation_uniform_random_n064_T0_8_seq_5_2he and chain A and resi 133+211+179 and elem C
show sticks, ablation_uniform_random_n064_T0_8_seq_5_2he and chain A and resi 65+134
color orange, ablation_uniform_random_n064_T0_8_seq_5_2he and chain A and resi 65+134 and elem C
show sticks, ablation_uniform_random_n064_T0_8_seq_5_2he and chain A and resi 132+158
color teal, ablation_uniform_random_n064_T0_8_seq_5_2he and chain A and resi 132+158 and elem C
distance d_SH_ablation_uni, ablation_uniform_random_n064_T0_8_seq_5_2he and chain A and resi 133 and name OG, ablation_uniform_random_n064_T0_8_seq_5_2he and chain A and resi 211 and name NE2
distance d_HD_ablation_uni, ablation_uniform_random_n064_T0_8_seq_5_2he and chain A and resi 211 and name ND1, ablation_uniform_random_n064_T0_8_seq_5_2he and chain A and resi 179 and name OD1+OD2

load pdbs/boltz2_pet_dimer_holo_pdbs/ablation_thermo_enriched_n064_T0_8_seq_4.pdb, ablation_thermo_enriched_n064_T0_8_seq_4_dimer
align ablation_thermo_enriched_n064_T0_8_seq_4_dimer and chain A, ref_IsPETase and chain A
hide everything, ablation_thermo_enriched_n064_T0_8_seq_4_dimer
show cartoon, ablation_thermo_enriched_n064_T0_8_seq_4_dimer and chain A
color gray85, ablation_thermo_enriched_n064_T0_8_seq_4_dimer and chain A
show sticks, ablation_thermo_enriched_n064_T0_8_seq_4_dimer and chain B
color yellow, ablation_thermo_enriched_n064_T0_8_seq_4_dimer and chain B and elem C
show sticks, ablation_thermo_enriched_n064_T0_8_seq_4_dimer and chain A and resi 137+215+183
color tv_red, ablation_thermo_enriched_n064_T0_8_seq_4_dimer and chain A and resi 137+215+183 and elem C
show sticks, ablation_thermo_enriched_n064_T0_8_seq_4_dimer and chain A and resi 64+138
color orange, ablation_thermo_enriched_n064_T0_8_seq_4_dimer and chain A and resi 64+138 and elem C
show sticks, ablation_thermo_enriched_n064_T0_8_seq_4_dimer and chain A and resi 136+162
color teal, ablation_thermo_enriched_n064_T0_8_seq_4_dimer and chain A and resi 136+162 and elem C
distance d_SH_ablation_the, ablation_thermo_enriched_n064_T0_8_seq_4_dimer and chain A and resi 137 and name OG, ablation_thermo_enriched_n064_T0_8_seq_4_dimer and chain A and resi 215 and name NE2
distance d_HD_ablation_the, ablation_thermo_enriched_n064_T0_8_seq_4_dimer and chain A and resi 215 and name ND1, ablation_thermo_enriched_n064_T0_8_seq_4_dimer and chain A and resi 183 and name OD1+OD2

load pdbs/boltz2_pet_dimer_holo_pdbs/petase_n032_T0_8_seq_24.pdb, petase_n032_T0_8_seq_24_dimer
align petase_n032_T0_8_seq_24_dimer and chain A, ref_IsPETase and chain A
hide everything, petase_n032_T0_8_seq_24_dimer
show cartoon, petase_n032_T0_8_seq_24_dimer and chain A
color gray85, petase_n032_T0_8_seq_24_dimer and chain A
show sticks, petase_n032_T0_8_seq_24_dimer and chain B
color yellow, petase_n032_T0_8_seq_24_dimer and chain B and elem C
show sticks, petase_n032_T0_8_seq_24_dimer and chain A and resi 130+208+176
color tv_red, petase_n032_T0_8_seq_24_dimer and chain A and resi 130+208+176 and elem C
show sticks, petase_n032_T0_8_seq_24_dimer and chain A and resi 62+131
color orange, petase_n032_T0_8_seq_24_dimer and chain A and resi 62+131 and elem C
show sticks, petase_n032_T0_8_seq_24_dimer and chain A and resi 129+155
color teal, petase_n032_T0_8_seq_24_dimer and chain A and resi 129+155 and elem C
distance d_SH_petase_n032_, petase_n032_T0_8_seq_24_dimer and chain A and resi 130 and name OG, petase_n032_T0_8_seq_24_dimer and chain A and resi 208 and name NE2
distance d_HD_petase_n032_, petase_n032_T0_8_seq_24_dimer and chain A and resi 208 and name ND1, petase_n032_T0_8_seq_24_dimer and chain A and resi 176 and name OD1+OD2

load pdbs/boltz2_holo_pdbs/ablation_balanced_unordered_n064_T0_8_seq_26.pdb, ablation_balanced_unordered_n064_T0_8_seq_26_2he
align ablation_balanced_unordered_n064_T0_8_seq_26_2he and chain A, ref_IsPETase and chain A
hide everything, ablation_balanced_unordered_n064_T0_8_seq_26_2he
show cartoon, ablation_balanced_unordered_n064_T0_8_seq_26_2he and chain A
color gray85, ablation_balanced_unordered_n064_T0_8_seq_26_2he and chain A
show sticks, ablation_balanced_unordered_n064_T0_8_seq_26_2he and chain B
color yellow, ablation_balanced_unordered_n064_T0_8_seq_26_2he and chain B and elem C
show sticks, ablation_balanced_unordered_n064_T0_8_seq_26_2he and chain A and resi 131+209+177
color tv_red, ablation_balanced_unordered_n064_T0_8_seq_26_2he and chain A and resi 131+209+177 and elem C
show sticks, ablation_balanced_unordered_n064_T0_8_seq_26_2he and chain A and resi 63+132
color orange, ablation_balanced_unordered_n064_T0_8_seq_26_2he and chain A and resi 63+132 and elem C
show sticks, ablation_balanced_unordered_n064_T0_8_seq_26_2he and chain A and resi 130+156
color teal, ablation_balanced_unordered_n064_T0_8_seq_26_2he and chain A and resi 130+156 and elem C
distance d_SH_ablation_bal, ablation_balanced_unordered_n064_T0_8_seq_26_2he and chain A and resi 131 and name OG, ablation_balanced_unordered_n064_T0_8_seq_26_2he and chain A and resi 209 and name NE2
distance d_HD_ablation_bal, ablation_balanced_unordered_n064_T0_8_seq_26_2he and chain A and resi 209 and name ND1, ablation_balanced_unordered_n064_T0_8_seq_26_2he and chain A and resi 177 and name OD1+OD2

load pdbs/boltz2_holo_pdbs/petase_n064_T0_8_seq_22.pdb, petase_n064_T0_8_seq_22_2he
align petase_n064_T0_8_seq_22_2he and chain A, ref_IsPETase and chain A
hide everything, petase_n064_T0_8_seq_22_2he
show cartoon, petase_n064_T0_8_seq_22_2he and chain A
color gray85, petase_n064_T0_8_seq_22_2he and chain A
show sticks, petase_n064_T0_8_seq_22_2he and chain B
color yellow, petase_n064_T0_8_seq_22_2he and chain B and elem C
show sticks, petase_n064_T0_8_seq_22_2he and chain A and resi 133+211+179
color tv_red, petase_n064_T0_8_seq_22_2he and chain A and resi 133+211+179 and elem C
show sticks, petase_n064_T0_8_seq_22_2he and chain A and resi 63+134
color orange, petase_n064_T0_8_seq_22_2he and chain A and resi 63+134 and elem C
show sticks, petase_n064_T0_8_seq_22_2he and chain A and resi 132+158
color teal, petase_n064_T0_8_seq_22_2he and chain A and resi 132+158 and elem C
distance d_SH_petase_n064_, petase_n064_T0_8_seq_22_2he and chain A and resi 133 and name OG, petase_n064_T0_8_seq_22_2he and chain A and resi 211 and name NE2
distance d_HD_petase_n064_, petase_n064_T0_8_seq_22_2he and chain A and resi 211 and name ND1, petase_n064_T0_8_seq_22_2he and chain A and resi 179 and name OD1+OD2

load pdbs/boltz2_holo_pdbs/ablation_balanced_unordered_n064_T0_8_seq_33.pdb, ablation_balanced_unordered_n064_T0_8_seq_33_2he
align ablation_balanced_unordered_n064_T0_8_seq_33_2he and chain A, ref_IsPETase and chain A
hide everything, ablation_balanced_unordered_n064_T0_8_seq_33_2he
show cartoon, ablation_balanced_unordered_n064_T0_8_seq_33_2he and chain A
color gray85, ablation_balanced_unordered_n064_T0_8_seq_33_2he and chain A
show sticks, ablation_balanced_unordered_n064_T0_8_seq_33_2he and chain B
color yellow, ablation_balanced_unordered_n064_T0_8_seq_33_2he and chain B and elem C
show sticks, ablation_balanced_unordered_n064_T0_8_seq_33_2he and chain A and resi 129+207+175
color tv_red, ablation_balanced_unordered_n064_T0_8_seq_33_2he and chain A and resi 129+207+175 and elem C
show sticks, ablation_balanced_unordered_n064_T0_8_seq_33_2he and chain A and resi 61+130
color orange, ablation_balanced_unordered_n064_T0_8_seq_33_2he and chain A and resi 61+130 and elem C
show sticks, ablation_balanced_unordered_n064_T0_8_seq_33_2he and chain A and resi 128+154
color teal, ablation_balanced_unordered_n064_T0_8_seq_33_2he and chain A and resi 128+154 and elem C
distance d_SH_ablation_bal, ablation_balanced_unordered_n064_T0_8_seq_33_2he and chain A and resi 129 and name OG, ablation_balanced_unordered_n064_T0_8_seq_33_2he and chain A and resi 207 and name NE2
distance d_HD_ablation_bal, ablation_balanced_unordered_n064_T0_8_seq_33_2he and chain A and resi 207 and name ND1, ablation_balanced_unordered_n064_T0_8_seq_33_2he and chain A and resi 175 and name OD1+OD2

load pdbs/boltz2_holo_pdbs/003_LCC_ICCG.pdb, 003_LCC_ICCG_2he
align 003_LCC_ICCG_2he and chain A, ref_IsPETase and chain A
hide everything, 003_LCC_ICCG_2he
show cartoon, 003_LCC_ICCG_2he and chain A
color gray85, 003_LCC_ICCG_2he and chain A
show sticks, 003_LCC_ICCG_2he and chain B
color yellow, 003_LCC_ICCG_2he and chain B and elem C
show sticks, 003_LCC_ICCG_2he and chain A and resi 132+209+177
color tv_red, 003_LCC_ICCG_2he and chain A and resi 132+209+177 and elem C
show sticks, 003_LCC_ICCG_2he and chain A and resi 62+133
color orange, 003_LCC_ICCG_2he and chain A and resi 62+133 and elem C
show sticks, 003_LCC_ICCG_2he and chain A and resi 131+157
color teal, 003_LCC_ICCG_2he and chain A and resi 131+157 and elem C
distance d_SH_003_LCC_ICCG, 003_LCC_ICCG_2he and chain A and resi 132 and name OG, 003_LCC_ICCG_2he and chain A and resi 209 and name NE2
distance d_HD_003_LCC_ICCG, 003_LCC_ICCG_2he and chain A and resi 209 and name ND1, 003_LCC_ICCG_2he and chain A and resi 177 and name OD1+OD2

load pdbs/boltz2_holo_pdbs/001_IsPETase.pdb, 001_IsPETase_2he
align 001_IsPETase_2he and chain A, ref_IsPETase and chain A
hide everything, 001_IsPETase_2he
show cartoon, 001_IsPETase_2he and chain A
color gray85, 001_IsPETase_2he and chain A
show sticks, 001_IsPETase_2he and chain B
color yellow, 001_IsPETase_2he and chain B and elem C
show sticks, 001_IsPETase_2he and chain A and resi 134+211+180
color tv_red, 001_IsPETase_2he and chain A and resi 134+211+180 and elem C
show sticks, 001_IsPETase_2he and chain A and resi 61+135
color orange, 001_IsPETase_2he and chain A and resi 61+135 and elem C
show sticks, 001_IsPETase_2he and chain A and resi 133+159
color teal, 001_IsPETase_2he and chain A and resi 133+159 and elem C
distance d_SH_001_IsPETase, 001_IsPETase_2he and chain A and resi 134 and name OG, 001_IsPETase_2he and chain A and resi 211 and name NE2
distance d_HD_001_IsPETase, 001_IsPETase_2he and chain A and resi 211 and name ND1, 001_IsPETase_2he and chain A and resi 180 and name OD1+OD2

zoom all and chain B, 8
