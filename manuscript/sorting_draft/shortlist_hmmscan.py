#!/usr/bin/env python3
"""Domain search of family representatives against Pfam-A and TIGRFAM 15.0 (pyhmmer hmmscan, E <= 1e-3 per domain,
reported per hit with full-sequence and domain E-values). Used to re-check the domain content of the function-unassigned
shortlist families and of the trace-gas neighbour families whose master-table Pfam field is empty.

Usage: shortlist_hmmscan.py REPS_FAA OUT_TSV HMM_DB [HMM_DB ...]
Command used (Shaheen III, 2 Dec 2026, pyhmmer 0.12.3, Pfam-A of the project's db/pfam-ibex, TIGRFAM 15.0 of
InterProScan 5.61-93.0):
  python shortlist_hmmscan.py reps.faa reps_domains.tsv Pfam-A.hmm TIGRFAMs_HMM.LIB
No randomness.
"""
import sys
import pyhmmer

FAA, OUT, DBS = sys.argv[1], sys.argv[2], sys.argv[3:]
alpha = pyhmmer.easel.Alphabet.amino()
with pyhmmer.easel.SequenceFile(FAA, digital=True, alphabet=alpha) as sf:
    seqs = sf.read_block()
lens = {s.name.decode() if isinstance(s.name, bytes) else s.name: len(s) for s in seqs}
with open(OUT, 'w') as fo:
    fo.write('query\tlength\tdb\ttarget\taccession\tdescription\tevalue\tdomain_evalue\tali_from\tali_to\n')
    for db in DBS:
        with pyhmmer.plan7.HMMFile(db) as hf:
            for hits in pyhmmer.hmmscan(seqs, hf, cpus=0, E=1e-3, domE=1e-3):
                q = hits.query.name if hasattr(hits, 'query') else hits.query_name
                q = q.decode() if isinstance(q, bytes) else q
                for h in hits:
                    if not h.included:
                        continue
                    for d in h.domains:
                        if not d.included:
                            continue
                        nm = h.name.decode() if isinstance(h.name, bytes) else h.name
                        ac = h.accession.decode() if isinstance(h.accession, bytes) else (h.accession or '-')
                        de = h.description.decode() if isinstance(h.description, bytes) else (h.description or '-')
                        fo.write(f'{q}\t{lens.get(q, "")}\t{db.split("/")[-1]}\t{nm}\t{ac}\t{de}\t{h.evalue:.2e}\t'
                                 f'{d.i_evalue:.2e}\t{d.alignment.target_from}\t{d.alignment.target_to}\n')
