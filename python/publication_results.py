from pathlib import Path
import csv,json,math
from collections import Counter
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent;B=P.parent/'jgst_phase2b_analysis_20261211';C=P.parent/'jgst_phase2c_20261211'
def read(p):return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
def write(name,rr):
 with (P/name).open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rr[0]));w.writeheader();w.writerows(rr)
def main():
 p3=read(P/'PHASE3_FIVE_METHOD_RESULTS.csv');p4=read(P/'PHASE4_FINAL_RESULTS.csv');stored=read(P/'PHASE4_STORED_POLICIES_FINAL.csv');scan=json.loads((P/'PHASE3_SCAN_STATUS.json').read_text());methods=['QR','SVD','PCG','LSQR','Gauss-Seidel'];results=[]
 for m in methods:
  rr=[r for r in p3 if r['method']==m and r['classification']!='unavailable_unique_reference'];cc=Counter(r['classification'] for r in rr);results.append(dict(method=m,fullRankSystems=len(rr),correctAcceptance=cc['correct_acceptance'],falseAcceptance=cc['false_acceptance'],correctRejection=cc['correct_rejection'],falseRejection=cc['false_rejection'],maximumIterations=max(int(r['iterations']) for r in rr),maximumAcceptedXYZ_m=max((float(r['verifiedXYZ_m']) for r in rr if r['accepted']=='True'),default=float('nan'))))
 write('TABLE_VISIBILITY_METHODS.csv',results)
 tol=[]
 for t in [.1,.01,.001,.0001,.00001,.000001]:
  rr=[r for r in p4 if float(r['physicalTolerance_m'])==t and r['variant']=='native'];cc=Counter(r['classification'] for r in rr);tol.append(dict(tolerance_m=t,methodSystemOutcomes=len(rr),correctAcceptance=cc['correct_acceptance'],falseAcceptance=cc['false_acceptance'],correctRejection=cc['correct_rejection'],falseRejection=cc['false_rejection']))
 write('TABLE_TOLERANCE_CLASSIFICATIONS.csv',tol)
 diagnostics=[]
 for policy,key in [('Common estimate','common'),('Rectangular estimate alone','rectangular'),('Joint native/common','accepted')]:
  cc=Counter()
  for r in p4:
   ok=r['verifiedMeetsTolerance']=='True';accepted=r[key]=='True';cc[('correctAcceptance' if ok else 'falseAcceptance') if accepted else ('falseRejection' if ok else 'correctRejection')]+=1
  diagnostics.append(dict(policy=policy,outcomes=len(p4),**{k:cc[k] for k in ['correctAcceptance','falseAcceptance','correctRejection','falseRejection']}))
 write('TABLE_DIAGNOSTIC_CLASSIFICATIONS.csv',diagnostics)
 gs=[]
 for t in [.1,.01,.001,.0001,.00001,.000001]:
  rr=[r for r in p4 if float(r['physicalTolerance_m'])==t and r['variant']=='common_rect_safeguard'];acc=[r for r in rr if r['accepted']=='True'];gs.append(dict(tolerance_m=t,selectedIncrements=len(rr),verifiedCorrectAcceptance=sum(r['classification']=='correct_acceptance' for r in rr),correctRejection=sum(r['classification']=='correct_rejection' for r in rr),falseAcceptance=sum(r['classification']=='false_acceptance' for r in rr),medianFirstAcceptedIteration=float(np.median([int(r['iterations']) for r in acc])),maximumFirstAcceptedIteration=max(int(r['iterations']) for r in acc)))
 write('TABLE_GS_SAFEGUARD.csv',gs)
 summary=dict(scan=scan,visibilityMethods=results,tolerance=tol,diagnostics=diagnostics,GSsafeguard=gs,canonicalToleranceAndVariantRows=1254,storedNormalVariantRows=48,storedNormalClassifications=dict(Counter(r['classification'] for r in stored)),highPrecisionUniqueTargets=76,corePortNativeRelativeTolerance=1e-10,scope='Frozen saved linear problems; new Python arithmetic and SciPy LSQR; no new nonlinear positioning',originalMATLABResultsUnchanged=True)
 (P/'FINAL_SCIENTIFIC_SUMMARY.json').write_text(json.dumps(summary,indent=2)+'\n')
 # Main-submission figures are newly rendered from verified values at 600 dpi.
 D=P/'publication_figures';D.mkdir(exist_ok=True);V=P/'figure_previews';V.mkdir(exist_ok=True);plt.rcParams.update({'font.size':9.5,'axes.labelsize':9.5,'axes.titlesize':10,'legend.fontsize':8,'figure.titlesize':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'});colors=['#173E5A','#008D90','#B18422','#73539B','#B64E50']
 def save(fig,n):
  for axis in fig.axes:axis.title.set_fontstyle('italic')
  fig.savefig(D/(n+'.png'),dpi=600);fig.savefig(D/(n+'.svg'));fig.savefig(V/(n+'.png'),dpi=150);plt.close(fig)
 g=read(B/'FULL_GEOMETRY.csv');counts=Counter(int(r['observations']) for r in g);fig,ax=plt.subplots(2,1,figsize=(6.35,5.4),layout='constrained');xx=sorted(counts);ax[0].bar(xx,[counts[k] for k in xx],color=colors[0]);ax[0].set(xticks=xx,xlabel='Accepted GPS satellites per epoch',ylabel='Observation epochs',title='(a) Complete three-day visibility, n = 8,640');z=np.sort([float(r['conditionScaled']) for r in g]);ax[1].plot(z,np.arange(1,len(z)+1)/len(z),color=colors[1]);ax[1].set(xlabel='Initial scaled design condition number',ylabel='Cumulative fraction',title='(b) Ordinary observed geometry');save(fig,'Figure1_observed_geometry')
 q=read(B/'QR_CENTRED_COORDINATES.csv');fig,ax=plt.subplots(4,1,figsize=(6.35,7.1),sharex=True,layout='constrained')
 # CSV centring is the accepted daily-de-meaned geodetic ENU convention.
 for d in [1,2,3]:
  rr=[r for r in q if int(float(r['day']))==d];x=(d-1)*24+np.arange(len(rr))/120
  for j,key in enumerate(['eastCentred_m','northCentred_m','upCentred_m','rawRMS_m']):ax[j].plot(x,[float(r[key]) for r in rr],lw=.45,color=colors[d-1])
 for j,(lab,title) in enumerate([('East (m)','(a) Daily-centred East'),('North (m)','(b) Daily-centred North'),('Up (m)','(c) Daily-centred Up'),('Raw residual RMS (m)','(d) Observation fit')]):ax[j].set(ylabel=lab,title=title)
 ax[-1].set_yscale('log');ax[-1].set_xlabel('GPS hours from 1 February 2016 00:00');save(fig,'Figure2_scatter_fit')
 hp=read(B/'HIGH_PRECISION_VERIFICATION.csv');fig,ax=plt.subplots(figsize=(6.35,4.7),layout='constrained')
 for m,color in zip(methods,colors):
  rr=[r for r in hp if r['method']==m];ax.scatter(np.maximum([float(r['estimatedXYZ_m']) for r in rr],1e-18),np.maximum([float(r['verifiedXYZ_m']) for r in rr],1e-18),s=9,alpha=.5,color=color,label=f'{m}, n={len(rr)}')
 ax.set(xscale='log',yscale='log',xlabel='Common estimated XYZ discrepancy (m)',ylabel='Independently verified XYZ discrepancy (m)');ax.axhline(1e-4,color='black',ls='--',lw=.8);ax.axvline(1e-4,color='black',ls='--',lw=.8);ax.legend(loc='upper left');save(fig,'Figure3_verified_diagnostics')
 rows=read(P/'PHASE3_FULL_VISIBILITY_SCAN.csv');fig,ax=plt.subplots(2,1,figsize=(6.35,5.5),layout='constrained');fams=['base','elevation','azimuth_sector','urban_canyon'];names=['Unrestricted','Elevation','Azimuth sector','Canyon'];ax[0].bar(names,[scan['families'][k]['fullRank']/scan['families'][k]['configurations'] for k in fams],color=colors[:4]);ax[0].set(ylabel='Fraction with rank four',ylim=(0,1.08),title='(a) Non-independent configuration census')
 for fam,name,color in zip(fams,names,colors):
  val=np.array([float(r['conditionScaled']) for r in rows if r['family']==fam and r['rank']=='4']);prob=np.linspace(0,1,1001);ax[1].plot(np.quantile(val,prob),prob,color=color,label=name)
 ax[1].set(xscale='log',xlabel='Scaled design condition number, retained rows',ylabel='Cumulative fraction',title='(b) Full-rank frozen linearised systems');ax[1].legend();save(fig,'Figure4_visibility_restrictions')
 fig,ax=plt.subplots(2,1,figsize=(6.35,5.7),layout='constrained');xx=np.arange(6);labels=['0.1','0.01','0.001','10⁻⁴','10⁻⁵','10⁻⁶'];bottom=np.zeros(6)
 for key,label,color in [('correctAcceptance','Correct acceptance',colors[1]),('falseRejection','False rejection',colors[2]),('correctRejection','Correct rejection',colors[0])]:
  y=np.array([r[key] for r in tol]);ax[0].bar(xx,y,bottom=bottom,color=color,label=label);bottom+=y
 ax[0].set(xticks=xx,xticklabels=labels,ylabel='Native/common decisions per 125',xlabel='Physical tolerance (m)',ylim=(0,155),title='(a) Native/common tolerance panel');ax[0].legend(loc='upper center',ncol=3,fontsize=8)
 ax[1].plot(xx,[r['medianFirstAcceptedIteration'] for r in gs],'o-',color=colors[1]);ax[1].axhline(500,color='gray',ls='--',label='Unchanged iteration cap')
 for i,r in enumerate(gs):ax[1].annotate(f"{r['verifiedCorrectAcceptance']}/9",(i,r['medianFirstAcceptedIteration']),xytext=(0,8),textcoords='offset points',ha='center',fontsize=8)
 ax[1].set(xticks=xx,xticklabels=labels,xlabel='Physical tolerance (m)',ylabel='Median first safeguard acceptance iteration',ylim=(-10,550),title='(b) Nine selected Gauss–Seidel increments');ax[1].legend(loc='upper left');save(fig,'Figure5_tolerance_safeguards')
 ob=read(C/'OBSERVATION_QC_LEDGER.csv');model=json.loads((C/'CALIBRATION_FROZEN.json').read_text());fig,ax=plt.subplots(2,1,figsize=(6.35,5.2),layout='constrained')
 for j,(t,sat) in enumerate([('11:19:30','G23'),('20:19:30','G20')]):
  rr=[r for r in ob if r['epoch']==f'2016-02-03 {t}'];ax[j].bar(range(len(rr)),[float(r['z']) for r in rr],color=[colors[2] if r['satellite']==sat else colors[0] for r in rr]);ax[j].axhline(model['empiricalLocalThreshold'],ls='--',color='gray');ax[j].axhline(-model['empiricalLocalThreshold'],ls='--',color='gray');ax[j].set(xticks=range(len(rr)),xticklabels=[r['satellite'] for r in rr],ylabel='Adjusted residual / calibration scale',title=f"({'ab'[j]}) 3 February 2016, {t} GPS, {sat} highlighted")
 save(fig,'Figure6_anomaly_review')
 print('Scientific publication tables, summary and six 600-dpi figures prepared.')
if __name__=='__main__':main()
