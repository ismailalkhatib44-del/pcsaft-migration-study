from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
O=Path(__file__).parent
rows=list(csv.DictReader((O/'Figure_8_property_data.csv').open()))
plt.rcParams.update({'font.family':'Arial','font.size':9,'axes.titlesize':10,'axes.titleweight':'bold','axes.labelweight':'bold','axes.edgecolor':'black','axes.linewidth':.7,'svg.fonttype':'none','pdf.fonttype':42})
fig,(a,b)=plt.subplots(1,2,figsize=(10,4.7),gridspec_kw={'width_ratios':[1,1.2]});fig.subplots_adjust(wspace=.43,bottom=.26,top=.87)
a.set_title('A  Ideal-gas heat capacity',loc='left',pad=15)
a.axvspan(90.729,100,color='#E4E4E4',zorder=0)
# Display the source's explicit linear relation and constant, not new candidate runs.
t=np.linspace(90,325,250);cp=43.5+(t-90.729)*.5/(100-90.729)
a.plot(t,cp,'--',color='black',lw=1.2);a.plot([90,325],[16.8,16.8],'--',color='black',lw=1.2)
# Exact ideal-gas expressions from the archived independent.jl; no EOS or candidate execution.
gasR=8.31446261815324
n=np.array([.008449,4.6942,3.4865,1.6572,1.4115]);theta=np.array([648.,1957.,3895.,5705.,15080.])
def reference_cp(sp,temp):
 temp=np.asarray(temp)
 if sp=='N2':return np.full_like(temp,3.5*gasR,dtype=float)
 q=theta[:,None]/temp.reshape(1,-1)
 return gasR*(4.0016+np.sum(n[:,None]*q*q*np.exp(-q)/(1-np.exp(-q))**2,axis=0))
for sp,marker in [('CH4','o'),('N2','^')]:
 rr=sorted([r for r in rows if r['property']=='Cp0_idealgas' and r['species']==sp],key=lambda r:float(r['T_K']))
 ts=[float(r['T_K']) for r in rr];ref=[float(r['independent']) for r in rr];val=[float(r['candidate']) for r in rr]
 assert np.allclose(reference_cp(sp,ts),ref,rtol=1e-12)
 a.plot(t,reference_cp(sp,t),'-',color='black',lw=1.4);a.scatter(ts,val,marker=marker,color='black',s=24,zorder=4)
a.annotate('extrapolated from\nthe calibration range',(245,43.5+(245-90.729)*.5/(100-90.729)),xytext=(162,56.5),fontsize=8,arrowprops={'arrowstyle':'-','lw':.7})
a.annotate('constant in the Titan code',(180,16.8),xytext=(115,23),fontsize=8,arrowprops={'arrowstyle':'-','lw':.7})
a.text(300,48,'CH$_4$, Titan code',fontsize=8,ha='right');a.text(310,30.5,'N$_2$, reference',ha='right',fontsize=8);a.text(324,38.4,'CH$_4$, reference',ha='right',fontsize=8)
a.text(310,13,'N$_2$, Titan code',ha='right',fontsize=8)
a.annotate('Calibration range\nof the Titan code',(95,60),xytext=(105,64),fontsize=7.5,ha='left',va='top',arrowprops={'arrowstyle':'-','lw':.6})
a.set(xlabel='Temperature (K)',ylabel='Ideal-gas $C_p$ (J mol$^{-1}$ K$^{-1}$)',xlim=(85,335),ylim=(10,66),xticks=[100,150,200,250,300])
a.legend([Line2D([],[],color='black',ls='-'),Line2D([],[],color='black',ls='--'),Line2D([],[],color='black',marker='o',ls='')],['Independent reference','Titan Fortran code','Selected submissions (symbols)'],loc='upper center',bbox_to_anchor=(.5,-.2),frameon=False,fontsize=8)
b.set_title('B  Deviation from the independent reference',loc='left',pad=15)
fields=['rho','alpha_V','T','Cp0_idealgas','Cp','Cv','ssound'];names=['Density','Thermal expansion','Temperature from\npressure and density','Ideal-gas $C_p$','$C_p$','$C_v$','Speed of sound'];ys=[0,1,2,3.6,4.6,5.6,6.6]
for f,y in zip(fields,ys):
 for sp,marker in [('CH4','o'),('N2','^')]:
  rr=[r for r in rows if r['property']==f and r['species']==sp]
  b.scatter([float(r['signed_deviation_percent']) for r in rr],[y+(-.09 if sp=='CH4' else .09)]*len(rr),marker=marker,color='black',s=24,zorder=3)
b.axvline(0,color='#777777',lw=.8)
b.text(-77,-.7,'From the residual part only',fontsize=7.5)
b.text(-77,2.95,'Using the ideal-gas heat capacity',fontsize=7.5)
b.set(xlabel='Deviation (%)',yticks=ys,yticklabels=names,ylim=(7.3,-1.1),xlim=(-80,80),xticks=[-80,-40,0,40,80]);b.tick_params(axis='y',length=0,labelsize=8)
b.legend([Line2D([],[],marker='o',color='black',ls=''),Line2D([],[],marker='^',color='black',ls='')],['CH$_4$','N$_2$'],loc='upper center',bbox_to_anchor=(.5,-.2),frameon=False,ncol=2,fontsize=8)
for ax in (a,b):
 ax.grid(axis='y',color='#E4E8EB',lw=.7);ax.set_axisbelow(True)
 ax.xaxis.label.set_fontweight('normal');ax.yaxis.label.set_fontweight('normal')
 for tick in ax.get_xticklabels()+ax.get_yticklabels():tick.set_fontweight('normal')
for ext in ['png','svg','pdf']:fig.savefig(O/f'Figure_8.{ext}',dpi=300,bbox_inches='tight')
with (O/'Figure_8_cp_curves.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['T_K','CH4_independent_Cp0_J_mol_K','N2_independent_Cp0_J_mol_K','CH4_Titan_Cp0_J_mol_K','N2_Titan_Cp0_J_mol_K'])
 w.writerows(zip(t,reference_cp('CH4',t),reference_cp('N2',t),cp,np.full_like(t,16.8)))
print('At 90.729 K: CH4 Titan=43.5; independent=',reference_cp('CH4',[90.729])[0])
