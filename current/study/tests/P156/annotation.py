import csv,gzip,collections
f='../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz'
windows=collections.defaultdict(dict)
focal=open('tests/P020/ids').read().strip()
for r in csv.DictReader(gzip.open(f,'rt'),delimiter='\t'):
 if r['focal_family']==focal:
  windows[r['genome'],r['contig'],int(r['focal_index'])][int(r['index'])]=r
labels=[]
for (_,_,i),w in windows.items():
 s=w[i]['strand']
 t=w.get(i-1 if s=='+' else i+1)
 if t and t['strand']==s and set(t['pfam'].split(','))=={'ADH_N','ADH_N_assoc','ADH_zinc_N'}:labels.append(t['product'])
print(len(windows),len(labels),collections.Counter(labels))
assert (len(windows),len(labels))==(368,321)
