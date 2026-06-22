# GWAS

## Data availability 


## Software version

```
bcftools v1.23.1
plink v2.0.0-a.6.9LM
regenie v4.1.2.gz
```

**📥 Inputs**  
• `inclusive.all_snps.vcf.gz`: joint variant call output for all chromosomes  
• `phenotypes.txt`: list of phenotypes. 27 columns indicate tested hosts and the last column indicates the mating type, as listed below.

```
1	Lednicky
2	UCDM2
3	Dandie
4	R4T57D
5	Valmine
6	Sabine
7	LSE57/15
8	UC DM10
9	Capitan
10	UCDM14
11	NunDm15
12	PIVT1309
13	CGDm16
14	LSE/18
15	NunDm17
16	Colorado
17	Ninja
18	Discovery
19	FrRsal-1
20	Argeles
21	RYZ2164
22	Salvius
23	RYZ910457
24	Bedford
25	Design
26	Kibrille
27	Bataille
28	mating type
```

```
bash run_gwas.sh
```


```
awk 'NR>1 && $12!="NA"' \
> gwas_regenie/phenotype_3/all/regenie/gwas_PHENO.regenie \
> | sort -grk12,12 \
> | head
15 1836769 15:1836769:C:T C T 0.681481 135 ADD 2.7873 0.574803 36.641 8.84768 NA
15 1836390 15:1836390:T:A T A 0.840741 135 ADD 2.69685 0.551821 33.3611 8.11612 NA
15 1835796 15:1835796:A:T A T 0.604478 134 ADD 2.59784 0.633608 32.8511 8.0022 NA
15 1837838 15:1837838:T:A T A 0.703704 135 ADD 2.63837 0.559656 32.2179 7.8607 NA
15 1835794 15:1835794:G:C G C 0.608209 134 ADD 2.56953 0.630637 31.6816 7.7408 NA
15 1835938 15:1835938:C:T C T 0.610687 131 ADD 1.68696 0.33297 30.8653 7.55819 NA
15 1835937 15:1835937:T:C T C 0.610687 131 ADD 1.68696 0.33297 30.8653 7.55819 NA
15 1835847 15:1835847:C:T C T 0.677778 135 ADD 2.12793 0.474892 30.3121 7.43436 NA
15 1836510 15:1836510:A:C A C 0.67037 135 ADD 2.29944 0.526992 29.9965 7.36368 NA
15 1835437 15:1835437:A:G A G 0.844444 135 ADD 2.53109 0.544193 29.9621 7.35598 NA
```
  
awk 'NR>1 && $12!="NA"' gwas_regenie/phenotype_4/all/regenie/gwas_PHENO.regenie | sort -grk12,12 | head
6 6785560 6:6785560:C:T C T 0.206294 143 ADD -3.44329 0.608761 42.1222 10.0668 NA
6 6785559 6:6785559:A:G A G 0.20979 143 ADD -3.39739 0.602169 41.389 9.90394 NA
6 6785406 6:6785406:A:T A T 0.199301 143 ADD -3.12865 0.606803 36.4806 8.81193 NA
6 6785403 6:6785403:C:G C G 0.199301 143 ADD -3.12865 0.606803 36.4806 8.81193 NA
6 6785628 6:6785628:T:C T C 0.202797 143 ADD -3.12617 0.58913 36.0423 8.71427 NA
6 6785739 6:6785739:G:T G T 0.206294 143 ADD -3.05462 0.589974 35.7895 8.6579 NA
6 6785323 6:6785323:C:T C T 0.199301 143 ADD -3.09019 0.607306 35.5415 8.60264 NA
6 6785583 6:6785583:A:G A G 0.216783 143 ADD -3.1115 0.596992 34.6839 8.41136 NA
6 6785733 6:6785733:A:G A G 0.20979 143 ADD -2.99036 0.583736 34.6603 8.4061 NA
6 6785317 6:6785317:T:C T C 0.199301 143 ADD -3.03373 0.595771 33.5075 8.1488 NA


awk 'NR>1 && $12!="NA"' gwas_regenie/phenotype_14/all/regenie/gwas_PHENO.regenie | sort -grk12,12 | head
12 1532748 12:1532748:G:C G C 0.842697 89 ADD 4.81749 1.21301 29.9563 7.35467 NA
12 1532760 12:1532760:T:C T C 0.837079 89 ADD 4.20113 1.05603 26.4526 6.56851 NA
12 1534398 12:1534398:T:C T C 0.803371 89 ADD 4.12102 0.994397 26.369 6.5497 NA
12 1534397 12:1534397:T:C T C 0.803371 89 ADD 4.12102 0.994397 26.369 6.5497 NA
12 1406102 12:1406102:G:C G C 0.595238 84 ADD 2.2309 0.546064 25.8266 6.42771 NA
12 1406094 12:1406094:A:C A C 0.594118 85 ADD 2.2283 0.545642 25.8057 6.423 NA
12 1532587 12:1532587:A:T A T 0.808989 89 ADD 4.0132 0.963238 25.6562 6.38937 NA
12 1563908 12:1563908:C:T C T 0.674157 89 ADD 2.03034 0.515054 25.1773 6.28156 NA
12 1532571 12:1532571:G:C G C 0.803371 89 ADD 3.88704 0.93099 24.7995 6.19645 NA
12 1532669 12:1532669:G:C G C 0.808989 89 ADD 3.82513 0.943855 24.4147 6.10973 NA


LEAD="6:6785560:C:T"

awk -v lead="$LEAD" '
NR==1 {print; next}
($3==lead || $6==lead)
' Chr6_ld_peak.vcor > Chr6_lead_ld.tsv

for r2 in 0.8 0.7 0.6 0.5 0.4 0.3 0.2; do   awk -v r2="$r2" '
  NR==1 {next}
  $NF >= r2 {
    chr=$1
    pos=$2
    if ($3 == "'$LEAD'") {chr=$4; pos=$5}
    if (min=="" || pos<min) min=pos
    if (max=="" || pos>max) max=pos
  }
  END {print "r2>=" r2, chr, min, max, max-min+1}
  ' Chr6_lead_ld.tsv; done
r2>=0.8 6 6785300 6785685 386
r2>=0.7 6 6785300 6785942 643
r2>=0.6 6 6785300 6785942 643
r2>=0.5 6 6785300 6786240 941
r2>=0.4 6 6646265 7083941 437677
r2>=0.3 6 5895340 7712444 1817105
r2>=0.2 6 5786683 7782604 1995922


LEAD="15:1836769:C:T"

awk -v lead="$LEAD" '
NR==1 {print; next}
($3==lead || $6==lead)
' Chr15_ld_peak.vcor > Chr15_lead_ld.tsv

for r2 in 0.8 0.7 0.6 0.5 0.4 0.3 0.2; do   awk -v r2="$r2" '
  NR==1 {next}
  $NF >= r2 {
    chr=$1
    pos=$2
    if ($3 == "'$LEAD'") {chr=$4; pos=$5}
    if (min=="" || pos<min) min=pos
    if (max=="" || pos>max) max=pos
  }
  END {print "r2>=" r2, chr, min, max, max-min+1}
  ' Chr15_lead_ld.tsv; done
r2>=0.8 15 1835543 1836528 986
r2>=0.7 15 1834617 1836583 1967
r2>=0.6 15 1834617 1836583 1967
r2>=0.5 15 1834617 1910712 76096*
r2>=0.4 15 1834617 1910712 76096
r2>=0.3 15 1821385 1910712 89328
r2>=0.2 15 1240982 2739295 1498314


LEAD="12:1532748:G:C"

awk -v lead="$LEAD" '
NR==1 {print; next}
($3==lead || $6==lead)
' Chr12_ld_peak.vcor > Chr12_lead_ld.tsv

for r2 in 0.8 0.7 0.6 0.5 0.4 0.3 0.2; do   awk -v r2="$r2" '
  NR==1 {next}
  $NF >= r2 {
    chr=$1
    pos=$2
    if ($3 == "'$LEAD'") {chr=$4; pos=$5}
    if (min=="" || pos<min) min=pos
    if (max=="" || pos>max) max=pos
  }
  END {print "r2>=" r2, chr, min, max, max-min+1}
  ' Chr12_lead_ld.tsv; done
  r2>=0.8 12 1532722 1532760 39
r2>=0.7 12 1532635 1533315 681
r2>=0.6 12 1409246 1534310 125065
r2>=0.5 12 1408596 1564235 155640*
r2>=0.4 12 1404222 1582645 178424
r2>=0.3 12 1065320 2428299 1362980
r2>=0.2 12 806113 2507378 1701266


