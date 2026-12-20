import gzip,sys,pandas
print(sys.version,pandas.__version__)
s={l.split()[0][1:] for l in gzip.open('../P053/members.gz','rt') if l.startswith('>') and 'partial=' in l}
x=[r.split() for r in open('extra')]
for a in [x,[r for r in x if r[-1]=='keep']]:
 print(len(a),len(set(r[0] for r in a)),len(set(r[1] for r in a)),sum(r[2] in s for r in a))
