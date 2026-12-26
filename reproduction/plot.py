"""Render the comparison after running reproduction/check.py. Requires matplotlib."""
from pathlib import Path
import csv
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import StrMethodFormatter
R=Path(__file__).resolve().parent
D=R.parent/'data'
def read(p):
    with p.open() as f:return list(csv.DictReader(f))
ink='#182f44'; teal='#00827e'; amber='#cd5627'; pale='#b8cad8'; blue='#3d74ae'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':ink,
  'axes.labelcolor':ink,'axes.edgecolor':pale,'axes.spines.top':False,'axes.spines.right':False,
  'axes.spines.left':False,'xtick.color':ink,'ytick.color':ink,'axes.titleweight':'bold',
  'axes.titlecolor':ink,'axes.titlesize':12,'pdf.fonttype':42})
def canvas(title,n=2):
    f,ax=plt.subplots(1,n,figsize=(10,3.95))
    f.subplots_adjust(left=.107,right=.969,top=.747,bottom=.2,wspace=.41)
    f.text(.04,.91,title,fontsize=16,weight='bold')
    for a in f.axes:
        a.tick_params(length=0,pad=6)
        a.set_axisbelow(True)
        a.grid(axis='y',lw=.55,color='#d9e0e4')
    return f,ax
def save(f,caption):
    f.text(.04,.033,caption,fontsize=9,color=ink)
    f.savefig(R/'comparison.png',dpi=205,facecolor='white')
    f.savefig(R/'comparison.pdf',metadata={'CreationDate':None,'ModDate':None})
f,(a,b)=canvas('Two historical examples and the published timing comparison')
x=read(R/'scores.csv')
for j,(k,label,col) in enumerate([('fsa','FSA',blue),('fsa.refined','Refined',teal),('muscle','MUSCLE',amber)]):
    a.bar([i+(j-1)*.24 for i in range(2)],[float(r['AMA']) for r in x if r['alignment']==k],width=.219,color=col,label=label)
a.set_xticks([0,1],['1gdoA','gal4']);a.set_ylim(0,1.06)
a.set_title('Accuracy on two alignment examples',pad=14)
a.legend(loc='upper center',frameon=False,ncol=3,fontsize=8,handlelength=1)
s=read(R/'speed.csv')
for key,name,col in [('serial','One processor',blue),('parallel','Ten processors',teal)]:
    b.plot([int(i['sequences']) for i in s],[int(i[key])/60 for i in s],marker='o',label=name,color=col)
b.set_title('Table 12  ·  Minutes in fast mode',pad=14)
b.set_ylim(bottom=0);b.set_xticks([100,200,300,500]);b.set_xlabel('Sequences');b.legend(frameon=False,loc='upper left')
save(f,'Left, independent scoring of archived alignment pairs. Right, published runtimes. At 500 sequences, 2,511 / 12,249 = 20.5%.')
