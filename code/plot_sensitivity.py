"""Sensitivity of observed agreement to RNA abundance, model and array inclusion."""
import sys
from pathlib import Path
import pandas as pd
import numpy as np
from plot_comparisons import configure,save_figure,plt,BLUE,ORANGE,TEXT
from matplotlib.ticker import StrMethodFormatter
base=Path(__file__).resolve().parents[1]/"supplementary_tables"
out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
s=pd.read_csv(base/"Table_S5_Sensitivity.csv").set_index("setting")
d=pd.read_csv(base/"Table_S5_Directions.csv")
d=d[(d.setting=="Original")&(d.both>0)]
o=pd.read_csv(base/"Table_S4_Array_omissions.csv")
configure()
fig=plt.figure(figsize=(180/25.4,158/25.4))
a,b,c=[fig.add_axes(v) for v in [(0.177,.656,.306,.242),(.177,.173,.306,.242),(.686,.173,.282,.725)]]
def panel(ax,letter,title):
    box=ax.get_position()
    if letter in ('a', 'b'):
        # Use the bar origin as the common left edge. Keep the tag in the gutter.
        left = box.x0
        y = box.y1 + .028
        fig.text(left - 2 / 180, y, letter, ha='right', fontsize=9, weight='bold', va='bottom')
        fig.text(left, y, title, fontsize=8.5, weight='bold', va='bottom')
    else:
        # Panel c includes the full array accession column.
        fig.text(box.x0-.132,box.y1+.028,letter,fontsize=9,weight='bold',va='bottom')
        fig.text(box.x0-.097,box.y1+.028,title,fontsize=8.5,weight='bold',va='bottom')
    ax.spines[['top','right','left']].set_visible(False)
    ax.tick_params(axis='y',length=0)
    ax.grid(axis='x',color='#E2E7EB',lw=1)
    ax.set_axisbelow(True)
    ax.tick_params(axis='x',labelsize=7)
panel(a,'a','Agreement by RNA abundance')
panel(b,'b','RNA model and gene selection')
panel(c,'c','Omitting one array at a time')
for y,(_,z) in zip([2,1,0],d.iterrows()):
    ratio=100*z.same_sign/z.both
    a.barh(y,100,color='#DFE5EA',height=.31)
    a.barh(y,ratio,color=BLUE,height=.31)
    a.text(0,y+.215,f"{z.same_sign:,} / {z.both:,}  ({ratio:.1f}%)",va='bottom',fontsize=7)
a.set(yticks=[2,1,0],yticklabels=d.mean21.tolist(),xlim=(0,100),ylim=(-.48,2.74),xticks=[0,25,50,75,100],xlabel="Same direction among genes\nsignificant in both studies (%)")
for y,key in zip([2,1,0],['Original','filtered','trend']):
    z=s.loc[key]
    b.barh(y,z.retained,color=BLUE,height=.38)
    b.barh(y,z.entered,left=z.retained,color=ORANGE,height=.38)
    b.text(z.agreement+40,y,f"{z.agreement:,}",va='center',fontsize=7)
b.set(yticks=[2,1,0],yticklabels=['Original','Filter','Filter + trend'],xlim=(0,1900),ylim=(-.5,2.62),xticks=[0,500,1000,1500],xlabel="Genes meeting agreement criteria")
b.xaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
b.legend(['Retained','New'],loc='upper left',bbox_to_anchor=(-.04,1.034),ncol=2,frameon=False,handlelength=1,handletextpad=.4,columnspacing=1.25,fontsize=6.8)
baseline=s.loc['Original','agreement']
c.axvline(baseline,ymax=.918,ls='--',lw=1,color='#616C78')
c.text(baseline,11.68,f'All arrays ({baseline:,})',ha='center',va='bottom',fontsize=7,color=TEXT)
for ix,z in o.iterrows():
    y=11-ix
    n=s.loc[z.omitted,'agreement']
    col={'DFU':BLUE,'DFS':ORANGE,'NFS':'#46847A'}[z.group]
    c.plot([n,baseline],[y,y],color=col,linewidth=1.25)
    c.scatter([n],[y],color=col,s=19,zorder=3)
    c.text(n+(-45 if n<baseline else 45),y,f'{n:,}',va='center',ha='right' if n<baseline else 'left',fontsize=6.9)
for k in [2.5,5.5]:c.axhline(k,color='#C7D1DA',lw=1)
c.set(yticks=list(range(11,-1,-1)),yticklabels=[f'{z.group}  {z.omitted}' for z in o.itertuples()],xlim=(610,2150),ylim=(-.63,12.36),xticks=[800,1200,1600,2000],xlabel="Genes meeting agreement criteria")
c.xaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
fig.canvas.draw()
ren=fig.canvas.get_renderer()
bounds=[ax.get_tightbbox(ren) for ax in (a,b,c)]
assert bounds[0].x1<bounds[2].x0 and bounds[1].x1<bounds[2].x0
assert all(fig.bbox.contains(r.x0,r.y0) and fig.bbox.contains(r.x1,r.y1) for r in bounds)
preview = '--preview' in sys.argv[2:]
save_figure(fig,out,'FigureS3',300 if preview else 600,not preview)
plt.close(fig)


