# proCAR2 TM modelling unit: DPF + WLTVALILGIFLGTFIAFWVVYLLW + VRS  (31 aa)
fab DPFWLTVALILGIFLGTFIAFWVVYLLWVRS, procar2_tm, ss=1
alter all, chain="A"
sort
save procar2_tm_ideal.pdb, procar2_tm
print "NRES:", cmd.count_atoms("name CA and polymer")
