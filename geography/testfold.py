import engine as e
import multiprocessing as mp
if __name__=='__main__':
 e.inputs()
 with mp.get_context('fork').Pool(5) as pool:
  list(pool.imap_unordered(e.fit,[(r,'test',k,'base') for r in e.regions for k in e.keys]))
