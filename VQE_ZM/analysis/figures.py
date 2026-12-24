"""Regenerate the numerical content of Figure 4 and the VQE subset of Figure 5."""
import argparse
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.patches import Circle
matplotlib.rcParams.update({'font.family':'DejaVu Sans','font.size':9.4,'pdf.fonttype':42,
                             'axes.spines.top':False,'axes.spines.right':False,
                             'axes.spines.left':False,'axes.spines.bottom':False})
ink='#132b3e'
muted='#4d6170'
line='#d6dfe5'
q='#5042b3'
teal='#006e72'
gold='#b86406'

def read(p):
    with p.open(encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f))

def finish(fig,p):
    fig.savefig(p.with_suffix('.pdf'),metadata={'Creator':'Matplotlib','CreationDate':None,'ModDate':None})
    fig.savefig(p.with_suffix('.png'),dpi=205)
    plt.close(fig)

def slab(ax,geo):
    ax.set_xlim(0,6.4)
    ax.set_ylim(-.7,8.4)
    ax.set_aspect('equal')
    ax.axis('off')
    for i,row in enumerate(geo):
        x=1.55+3.25*i
        ax.text(x,7.92,['Bare film','Beneath SrO'][i],ha='center',color=ink,weight='bold',fontsize=9.7)
        if i:
            ax.plot([x-1.15,x+1.15],[6.85,6.85],color='#f5e8ce',lw=20,solid_capstyle='round')
            ax.text(x,6.85,'SrO layer',va='center',ha='center',color='#8a4b09',size=9)
        y=2.7
        for u,v in [(0,1.82),(-1.18,0),(1.18,0),(0,-1.66),(.72,.82),(-.72,-.82)]:
            ax.plot([x,x+u],[y,y+v],color='#7e919d',zorder=0,lw=1.45)
            ax.add_patch(Circle((x+u,y+v),.27,fc='white',ec=muted,lw=1.15))
            ax.text(x+u,y+v,'O',ha='center',va='center',size=8.0,color=muted)
        ax.add_patch(Circle((x,y),.385,fc=teal,ec='none'))
        ax.text(x,y,'Co',ha='center',va='center',color='white',size=8.8,weight='bold')
        ax.add_patch(Circle((x,y+2.9),.27,fc='white',linestyle='--',ec=gold,lw=1.1))
        ax.annotate('',xy=(x+.47,y+3.1),xytext=(x+.47,y+1.59),
                    arrowprops=dict(arrowstyle='-|>',lw=1.4,color=gold))
        ax.text(x-.05,.12,f"{float(row['distance_A']):.4f} Å",color=ink,ha='center',weight='bold')
    ax.text(3.18,-.52,'Initial Co–O bond length',ha='center',color=muted,fontsize=8.8)

def forest(fig,rect,rows,panel):
    ax=fig.add_axes(rect)
    B=panel=='B'
    ax.set_xlim((59.98,61.255) if B else (-115,222))
    ticks=[60,60.4,60.8,61.2] if B else [-100,0,100,200]
    ax.set_xticks(ticks)
    ax.tick_params(axis='x',colors=muted,labelsize=8.6,length=0,pad=5)
    ax.set_ylim(len(rows)-.4,-.57)
    ax.set_yticks([])
    ax.set_axisbelow(True)
    ax.grid(axis='x',color=line,linewidth=.65)
    ax.axvline(float(rows[-1]['contrast_meV']) if B else 0,ls='--',lw=1,color='#8195a1',zorder=1)
    for i,r in enumerate(rows):
        v=float(r['contrast_meV'])
        c=ink if r['source'] in ['classical','CASCI'] else q
        m='D' if r['source']=='CASCI' else ('s' if r['series']=='Mean' else 'o')
        if r['low95_meV']:
            lo,hi=float(r['low95_meV']),float(r['high95_meV'])
            ax.errorbar(v,i,xerr=[[v-lo],[hi-v]],capsize=3.4,fmt='none',ecolor=c,lw=1.3,zorder=3)
        filled=r['source']=='CASCI' or r['series'] in ['Mean','Pre-run','Post-run']
        ax.plot(v,i,m,markersize=5.7,mfc=c if filled else 'white',mew=1.25,mec=c,zorder=4)
        ax.text(-.055,i,r['series'],transform=ax.get_yaxis_transform(),ha='right',va='center',
                fontsize=9.0,color=c,weight='bold' if r['series']=='Mean' else 'normal')
        ax.text(1.04,i,format(v,'.3f' if B else '.2f'),transform=ax.get_yaxis_transform(),
                va='center',color=c,fontsize=8.8,weight='bold' if r['series']=='Mean' else 'normal')
    ax.set_xlabel('Stretching-cost difference (meV)',color=ink,fontsize=9.2,labelpad=8)

def table3(out,base):
    """Make a stand-alone table from computed values. Targets enter only the separate audit CSVs."""
    points=read(out/'table3_points.csv')
    checks={(int(r['example']),r['row'],r['column']):float(r['computed']) for r in points}
    bounds={(r['column'],r['bound']):float(r['value_meV']) for r in read(out/'table3_intervals.csv')}
    fig=plt.figure(figsize=(11.9,8.3))
    fig.text(.046,.935,'Table 3    Four geometries and their stretching-cost differences',color=ink,weight='bold',size=16)
    fig.text(.046,.895,'Recomputed values  /  Energies and hopping parameters are in eV. Differences and intervals are in meV.',color=muted,size=10.2)
    def rule(y,color=line,width=.7):
        fig.add_artist(plt.Line2D([.046,.956],[y,y],transform=fig.transFigure,c=color,lw=width))
    for ix,top in [(1,.827),(2,.484)]:
        if ix==1:
            title='Example 1    Eleven orbitals, sixteen electrons'
            cols=['starting_state','two_states','four_states','exact','nominal_without_noise','measured']
            headers=['Initial state','Two states','Four states','Exact','Nominal ideal','Measured']
        else:
            title='Example 2    Two orbitals, two electrons'
            cols=['hopping','exact','angles_found','raw','pre','post']
            headers=['Hopping t','Exact','Trained ideal','Raw','Pre-run','Post-run']
        fig.text(.046,top,title,color=teal,weight='bold',size=12.6)
        pos=[.337,.45,.562,.685,.815,.952]
        rule(top-.018,teal,1)
        for x,h in zip([.046]+pos,['Geometry']+headers):
            fig.text(x,top-.05,h,ha='left' if x<.1 else 'right',size=9.7,color=muted,weight='bold')
        rule(top-.062)
        for j,(key,label) in enumerate(zip(['Bare','Bare stretched','SrO','SrO stretched','Difference'],
                                          ['Bare film','Bare film, stretched','SrO-coated','SrO-coated, stretched','Difference (meV)'])):
            y=top-.095-j*.041
            if j==4:
                rule(y+.028)
            color=ink if j<4 else q
            weight='normal' if j<4 else 'bold'
            fig.text(.046,y,label,color=color,weight=weight,size=10.1)
            for ci,(col,x) in enumerate(zip(cols,pos)):
                v=checks.get((ix,key,col))
                digits=6 if j<4 else 1 if ix==2 and ci>=3 else 3
                text='—' if v is None else f'{v:.{digits}f}'.replace('-','−')
                fig.text(x,y,text,ha='right',color=color,weight=weight,size=10.1)
        if ix==2:
            y-=.042
            fig.text(.046,y,'95% interval (meV)',color=ink,size=10.1)
            for col,x in zip(cols,pos):
                t='—' if (col,'lower') not in bounds else f"[{bounds[col,'lower']:.1f}, {bounds[col,'upper']:.1f}]".replace('-','−')
                fig.text(x,y,t,ha='right',color=ink,size=9.6)
        rule(y-.014,teal,1)
    fig.text(.046,.122,'Example 1',weight='bold',color=ink,size=9.7)
    fig.text(.15,.122,f'The nominal angles give {checks[1,"Difference","nominal_without_noise"]:.3f} meV. Replaying the recorded gates gives '
             f"{checks[1,'Difference','archived_qcis_without_noise']:.3f} meV.",color=ink,size=9.7)
    fig.text(.15,.096,'The measured column uses the recorded counts. Two stretched SrO probe settings differ from the nominal preparation.',color=muted,size=9.3)
    fig.text(.046,.058,'Example 2',weight='bold',color=ink,size=9.7)
    fig.text(.15,.058,'Trained ideal uses the full-precision hardware angles without noise. The last three columns use the same counts.',color=ink,size=9.7)
    finish(fig,base/'table3')

def figures(out):
    base=out/'figures'
    base.mkdir(exist_ok=True)
    table3(out,base)
    geo=read(out/'figure4a_geometry.csv')
    data=read(out/'figure4bc.csv')
    fig=plt.figure(figsize=(13,5.55))
    fig.text(.028,.924,'Cobalt–oxygen stretching on bare and SrO-coated films',weight='bold',fontsize=15,color=ink)
    fig.text(.028,.865,'The difference is the stretching cost on the bare film minus the cost beneath SrO. The two plots use different scales.',fontsize=10,color=muted)
    for x,head in [(.028,'A   Local geometry'),(.289,'B   Eleven orbitals'),(.627,'C   Two orbitals')]:
        fig.text(x,.762,head,weight='bold',fontsize=11.5,color=ink)
    slab(fig.add_axes([.025,.245,.218,.48]),geo)
    forest(fig,[.382,.254,.161,.467],[r for r in data if r['panel']=='B'],'B')
    forest(fig,[.753,.254,.169,.467],[r for r in data if r['panel']=='C'],'C')
    fig.text(.027,.131,f"Top O displacement   +{float(geo[0]['displacement_A']):.3f} Å",color=gold,fontsize=9.3)
    fig.text(.027,.080,'Schematic geometry.',color=muted,fontsize=8.7)
    fig.text(.289,.097,'Runs show 95% bootstrap intervals.\nThe mean uses a Student interval within one cycle.\nStretched SrO uses two different preparations.',color=muted,fontsize=8.7,linespacing=1.37,va='center')
    fig.text(.627,.097,'Trained angles are evaluated without noise.\nRaw counts use a normal 95% interval. Pre-run and\npost-run calibrations use the same endpoint counts.',color=muted,fontsize=8.7,linespacing=1.37,va='center')
    finish(fig,base/'figure4')
    stats=read(out/'figure5_vqe.csv')
    fig=plt.figure(figsize=(9.2,4.38))
    fig.text(.044,.885,'Error scales in the two processor examples',color=ink,fontsize=15,weight='bold')
    fig.text(.044,.808,'Figure 5A, VQE data only. The first three rows are differences from reference values.',color=muted,fontsize=9.6)
    ax=fig.add_axes([.428,.25,.413,.47])
    ax.set_xscale('log')
    ax.set_xlim(.1,130)
    ax.set_ylim(3.5,-.5)
    ax.set_yticks([])
    ax.set_xticks([.1,1,10,100],['0.1','1','10','100'])
    ax.minorticks_off()
    ax.tick_params(axis='x',length=0,colors=muted)
    ax.grid(axis='x',color=line,lw=.8)
    for i,r in enumerate(stats[:4]):
        v=float(r['value'])
        c=teal if i<3 else q
        ax.text(-.06,i,r['quantity'],ha='right',va='center',transform=ax.get_yaxis_transform(),color=ink)
        ax.plot([.1,v],[i,i],color=c,lw=1.6)
        ax.plot(v,i,'o' if i<3 else 'D',color=c,ms=6.3)
        ax.text(1.07,i,f'{v:.3f}',ha='left',va='center',transform=ax.get_yaxis_transform(),color=c,weight='bold')
    ax.set_xlabel('Energy scale (meV, logarithmic)',labelpad=6,color=ink)
    fig.text(.044,.065,f"Figure 5C   Both experiments used {stats[-1]['value']} physical qubits. The standard error describes sampling at fixed angles.",color=muted,fontsize=9.2)
    finish(fig,base/'figure5_vqe')
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,required=True)
    figures(ap.parse_args().out)
