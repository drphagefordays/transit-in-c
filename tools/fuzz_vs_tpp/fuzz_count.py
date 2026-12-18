#!/usr/bin/env python3
"""Differential fuzz: `fast_tpp count` vs upstream TRANSIT tpp_tools.py template_counts, on a
synthetic genome and random SAM records: every whitelisted flag plus mate-unmapped, R2,
supplementary (0x800) and secondary flags; soft-clips, indels, off-target replicon, TLEN
both signs and across the 2 kb improper cap, failed barcodes (XXXXXXXXXX).

Usage: TPP_TOOLS=/path/to/transit/src/pytpp/tpp_tools.py \
       python3 -I fuzz_count.py FAST_TPP_BIN SEED N_RECORDS WORKDIR ALLOW_IMPROPER(0|1)
With ALLOW_IMPROPER=1 differences are expected: fast_tpp has no 2 kb cap on flags 81/97.
"""
import sys, random, subprocess, os, importlib.util, types
spec = importlib.util.spec_from_file_location("tpp_tools", os.environ.get("TPP_TOOLS", "tpp_tools.py"))
T = importlib.util.module_from_spec(spec); spec.loader.exec_module(T)
T.message = lambda s: None
binp, seed, N, wd, improper = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5]=="1"
os.makedirs(wd, exist_ok=True); rng = random.Random(seed)
G = "".join(rng.choice("ACGTTA") for _ in range(3000))  # TA-rich
with open(f"{wd}/ref.fna","w") as f: f.write(">chr1 test\n"+"\n".join(G[i:i+60] for i in range(0,len(G),60))+"\n")
tas=[i+1 for i in range(len(G)-1) if G[i:i+2]=="TA"]
flags=[0,16,81,83,97,99,65,67,73,89,113,115,129,131,145,147,161,163,2115,2131,2147,2163,339,355,69,137,77,141]
bcs=["XXXXXXXXXX"]+["".join(rng.choice("ACGT") for _ in range(rng.choice([5,9,10,12]))) for _ in range(30)]
lines=["@SQ\tSN:chr1\tLN:%d"%len(G),"@SQ\tSN:other\tLN:1000","@PG\tID:bwa\tPN:bwa"]
bcmap={}
for i in range(N):
    fl=rng.choice(flags); L=rng.randint(15,140)
    if rng.random()<0.8:
        ta=rng.choice(tas); pos = ta+2 if not fl&16 else ta-L
    else: pos=rng.randint(1,len(G))
    pos=max(pos,1)
    cig = rng.choice([f"{L}M",f"{L}M",f"{L}M",f"5S{L-5}M",f"{L-3}M1I2M",f"{L-2}M2D"])
    rn = "chr1" if rng.random()<0.95 else "other"
    tl = rng.choice([1,-1])*rng.choice([rng.randint(30,600), rng.randint(1900,2100), rng.randint(2001,90000)])
    bc=rng.choice(bcs); qn=f"{i}|{bc}"; bcmap[qn]=bc
    lines.append("\t".join([qn,str(fl),rn,str(pos),"60",cig,"=",str(pos),str(tl),"A"*L,"I"*L]))
open(f"{wd}/in.sam","w").write("\n".join(lines)+"\n")
with open(f"{wd}/bc","w") as f:
    for k,v in bcmap.items(): f.write(f">{k}\n{v}\n")
# count checks extract's tot_tgtta against the primary R1 records it sees (flag 0x40, not 0x900)
n_primary_r1=sum(1 for l in lines if not l.startswith("@") and (int(l.split("\t")[1])&0x40) and not (int(l.split("\t")[1])&0x900))
open(f"{wd}/st","w").write(f"tot_reads\t{N}\ntot_tgtta\t{n_primary_r1}\n")
args=[binp,"count","--ref",f"{wd}/ref.fna","--stats-tmp",f"{wd}/st","--output",f"{wd}/c"]+(["--allow-improper"] if improper else [])
subprocess.run(args,stdin=open(f"{wd}/in.sam"),capture_output=True,check=True)
v=types.SimpleNamespace(num_replicons=1,transposon="Himar1",allow_improper=improper,proper_read_pairs=0,improper_read_pairs=0)
P=T.template_counts(f"{wd}/ref.fna",f"{wd}/in.sam",f"{wd}/bc",v)[0]
C=[list(map(int,l.split("\t"))) for l in open(f"{wd}/c.counts").read().splitlines()[1:]]
diff=[(a,b) for a,b in zip(C,P) if a!=b]
stats={l.split(":")[0][2:]:(l.split(":",1)[1].split() or [""])[0] for l in open(f"{wd}/c.tn_stats") if ":" in l and l.startswith("# ")}
# Python max_site rule: stable sort by templates, take last
Ps=sorted(P,key=lambda x:x[-1]); py_max=(Ps[-1][6],Ps[-1][0])
print(f"seed={seed} improper={improper} rec={N} sites C={len(C)} Py={len(P)} differing_sites={len(diff)} templ C={sum(x[6] for x in C)} Py={sum(x[6] for x in P)} "
      f"mapped C={stats['mapped_reads']} Py={v.mapped} r1 C={stats['reads1_mapped']} Py={v.r1} r2 C={stats['reads2_mapped']} Py={v.r2} "
      f"proper C={stats['properly_mapped_read_pairs']} Py={v.proper_read_pairs} improper C={stats['improperly_mapped_read_pairs']} Py={v.improper_read_pairs} "
      f"max_site C={stats['max_site (coordinate)']} Py={py_max[1]} (max={py_max[0]})")
for a,b in diff[:3]: print(" C",a,"\n P",b)
