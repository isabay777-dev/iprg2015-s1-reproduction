"""Reproduce Supplementary Table S1 directly from the original, checksum-verified PRIDE mzTab."""
import csv
import gzip
import hashlib
import itertools
import json
import math
import re
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median, pstdev

ROOT = Path(__file__).resolve().parent

def read_csv(name, delimiter=','):
    with (ROOT/name).open(newline='') as stream:
        return list(csv.DictReader(stream,delimiter=delimiter))

def reconstruct(path):
    with path.open('rb') as file:
        checksum=hashlib.sha1()
        for block in iter(lambda:file.read(1<<20),b''):checksum.update(block)
    if checksum.hexdigest()!='25cab601aa24636fb04da229a08e9392071f448c':
        raise ValueError('Expected the original PRIDE PXD010981 mzTab.gz')
    constants=json.loads((ROOT/'parameters.json').read_text())
    runs={r['run']:r['condition'] for r in read_csv('run_design.csv')}
    target={r['masked_accession']:{f'Condition{i}':float(r[f'condition_{i}']) for i in range(1,5)}
            for r in read_csv('Reference_doses_fmol.csv')}
    background={r['Entry'] for r in read_csv('uniprot_taxonomy.tsv','\t') if r['Organism (ID)']=='559292'}-set(target)
    meta={}; features=defaultdict(list)
    with gzip.open(path,'rt') as fp:
        for line in fp:
            row=line.rstrip('\r\n').split('\t')
            if row[0]=='MTD':meta[row[1]]=row[2]
            elif row[0]=='PEH':
                keys={name:i for i,name in enumerate(row)}
                indices={}
                for i in range(1,13):
                    assay=meta[f'study_variable[{i}]-assay_refs']
                    run=meta[assay+'-ms_run_ref']
                    name=Path(meta[run+'-location']).stem.replace('-','_')
                    indices[keys[f'peptide_abundance_study_variable[{i}]']]=name
                assert set(indices.values())==set(runs)
            elif row[0]=='PEP':
                if [row[keys[k]] for k in ('unique','opt_global_protein_references','opt_global_target_decoy')]!=['1','unique','target']:continue
                hit=re.fullmatch(r'(?:sp|tr)\|([A-Z0-9]+)\|[^|; ]+',row[keys['accession']])
                if not hit or (hit[1] not in target and hit[1] not in background):continue
                for j,run in indices.items():
                    try:value=float(row[j])
                    except ValueError:continue
                    if value>0 and math.isfinite(value):features[hit[1],run].append(math.log2(value))
            elif row[0]=='PSH':break
    profiles=defaultdict(lambda:defaultdict(list))
    for (protein,run),v in features.items():
        profiles[protein][runs[run]].append(median(v))
    errors=defaultdict(list); proteins=defaultdict(set)
    for protein,arms in profiles.items():
        stratum='spike' if protein in target else 'yeast'
        for a,b in itertools.combinations(sorted(arms),2):
            x,y=arms[a],arms[b]
            if min(len(x),len(y))<2:continue
            delta=median(y)-median(x)
            truth=math.log2(target[protein][b]/target[protein][a]) if protein in target else 0.0
            predictors=[delta,pstdev(x),pstdev(y),len(x),len(y)]
            elastic=constants['intercept']+sum((v-m)/s*c for v,m,s,c in zip(predictors,constants['mean'],constants['scale'],constants['coef']))
            for method,pred in [('raw_difference',delta),('elastic_net',elastic)]:
                errors[stratum,method].append(abs(pred-truth))
                proteins[stratum,method].add(protein)
    for r in read_csv('Supplementary_Table_S1.csv'):
        k=(r['stratum'],r['method']);e=errors[k]
        assert (len(proteins[k]),len(e))==(int(r['proteins']),int(r['contrasts']))
        for label,rad in [('covered_at_preset',constants['radii'][k[1]]),('covered_width_2.131',constants['radii']['raw_difference']),('covered_width_3.028',constants['radii']['elastic_net'])]:
            assert sum(x<=rad for x in e)==int(r[label]),(k,label)
        assert abs(sum(e)/len(e)-float(r['MAE_log2']))<0.00000051
        print(k[0],k[1],len(e),round(sum(e)/len(e),6),'OK')

if __name__=='__main__':
    if len(sys.argv)!=2:raise SystemExit('Usage: python3 replay_iprg2015.py /path/to/iPRG2015_targeted_only.mzTab.gz')
    reconstruct(Path(sys.argv[1]))
