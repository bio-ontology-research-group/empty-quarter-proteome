from pathlib import Path
import subprocess,sys
D=Path('figure-work').resolve()
D.mkdir(exist_ok=True)
Path('figures/sorting').mkdir(exist_ok=True,parents=True)
base=Path('../analysis').resolve()
sd=base/'sorting_draft'
rev=base/'revision'
out=Path('figures/sorting').resolve()
a=(sd/'make_overview_figure.py').read_text()
a=a[:a.index('            if k in (')] + '''            if w > 12:
                c.text(left+w/2,yy,f'{int(val):,}',ha='center',va='center',fontsize=6.2,color='white' if col==BLUE else INK)
            elif k=='sequence-dark':
                c.annotate(f'{int(val):,}',(left+w/2,yy+.20),xytext=(max(20,left-13),yy+.44),fontsize=5.8,ha='center',arrowprops=dict(arrowstyle='-',lw=.45))
            else:
                c.annotate(f'{int(val):,}',(left+w/2,yy+.20),xytext=(102,yy+.44),fontsize=5.8,ha='center',arrowprops=dict(arrowstyle='-',lw=.45))
'''+a[a.index('            left += w'):]
a=a.replace("c.set_xlim(0, 100)","c.set_xlim(0, 107); c.set_ylim(-.48,2.7)")
(D/'overview.py').write_text(a)
subprocess.run([sys.executable,D/'overview.py',sd/'results/overview',D],check=True)
(out/'fig_sorting_overview.pdf').write_bytes((D/'fig_sorting_overview.pdf').read_bytes())
a=(sd/'make_marker_figure.py').read_text().replace('fontsize=5.5','fontsize=5.0').replace('figsize=(7.0,','figsize=(7.0,').replace('if r:a.text','a.text').replace('if w:a.text','a.text').replace('fontsize=5.0','fontsize=4.5')
(D/'marker.py').write_text(a)
a=(rev/'marker_figure.py').read_text().replace("out=Path(__file__).resolve().parent","out=rev").replace('dir=out','dir=D').replace("r.parent/'make_marker_figure.py'","D/'marker.py'").replace("out.parent/'figures/sorting'","D").replace("tsv',out)","tsv',D)")
exec(a)
out=Path('figures/sorting').resolve()
(out/'fig_sorting_markers.pdf').write_bytes((D/'fig_sorting_markers.pdf').read_bytes())
a=(rev/'annotations/publish.py').read_text()
a=a[:a.index('    bins =')] + '''    perf=pd.read_table(OUT.parent/'mask/summary.tsv').query('choice=="fixed"')
    for mask,dx,color,lab in [(False,-.17,BLUE,'Other test labels visible'),(True,.17,ORANGE,'All test labels masked')]:
        vals=perf[perf.masked==mask].set_index('rule').loc[['permissive','strict'],'weighted']*100
        x=np.arange(2)+dx
        a.bar(x,vals,width=.33,color=color,label=lab)
        for i,v in enumerate(vals):a.text(x[i],v+2,f'{v:.0f}',ha='center',fontsize=7)
    a.set_xticks([0,1],['Permissive','Strict'],fontsize=7)
    a.set(ylabel='Weighted precision (%)',ylim=(0,109),yticks=[0,25,50,75,100])
    a.legend(fontsize=6,loc='upper left',frameon=False)
'''+a[a.index('    label(a, "a")'):]
a=a.replace('Release-supported','Member-filtered').replace('fig.savefig(OUT','fig.savefig(out').replace('    neighbour_rows(calls, known, a, counts)','').replace('    categorical_fitness_rows()','')
sys.path.insert(0,str(rev/'annotations'))
exec(a)
out=Path('figures/sorting').resolve()
