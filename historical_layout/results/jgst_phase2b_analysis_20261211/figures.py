from pathlib import Path
import csv,json,sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent;F=P/'JGST_PHASE2B_PUBLICATION_FIGURES';F.mkdir(exist_ok=True)
def read(n):return list(csv.DictReader((P/n).open(encoding='utf-8-sig')))
def num(r,k):
 try:return float(r[k])
 except:return np.nan
def yes(r,k):return r.get(k) in ['True','1','1.0']
M=['QR','SVD','PCG','LSQR','Gauss-Seidel'];COL=['#173b59','#168a89','#ba8a25','#7660a3','#b54e4e']
def save(fig,n):
 fig.savefig(F/(n+'.png'),dpi=300,bbox_inches='tight');fig.savefig(F/(n+'.svg'),bbox_inches='tight');plt.close(fig)
def main():
 plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold','svg.fonttype':'none'})
 conv=read('METHOD_CONVERGENCE.csv');vis=read('VISIBILITY_DISTRIBUTION.csv');geo=read('FULL_GEOMETRY.csv');a=read('FULL_ATTEMPT_RESULTS.csv');lin=read('FULL_LINEAR_DIAGNOSTICS.csv')
 fig,ax=plt.subplots(figsize=(7.2,3.8),layout='constrained');x=np.arange(3);w=.15
 for i,m in enumerate(M):
  rr=[r for r in conv if r['method']==m and r['day']!='pooled'];v=[num(r,'convergedPercent') for r in rr];ax.bar(x+(i-2)*w,v,w,label=m,color=COL[i]);
 ax.set_xticks(x,['1 February','2 February','3 February']);ax.set_ylabel('Nonlinear convergence (%)');ax.set_ylim(0,110);ax.set_yticks([0,25,50,75,100]);ax.legend(ncol=5,loc='upper center',fontsize=8);ax.set_title('Unscreened observed epochs: 2,880 attempts per method per day');ax.grid(axis='y',alpha=.18);save(fig,'F1_daily_convergence')
 fig,axs=plt.subplots(1,2,figsize=(7.2,3.3),layout='constrained');counts=sorted({int(num(r,'acceptedSatellites')) for r in vis})
 for j,d in enumerate(['1','2','3']):
  rr=[r for r in vis if r['day']==d];axs[0].bar(np.array(counts)+(j-1)*.23,[next((num(r,'epochs') for r in rr if int(num(r,'acceptedSatellites'))==n),0) for n in counts],width=.23,color=COL[j],label=f'Day {d}')
 axs[0].set_xticks(counts);axs[0].set_xlabel('Accepted satellites per epoch');axs[0].set_ylabel('Epoch count');axs[0].legend(fontsize=8)
 for j,d in enumerate([1,2,3]):
  values=np.sort([num(r,'conditionScaled') for r in geo if int(num(r,'day'))==d]);axs[1].plot(values,np.arange(1,len(values)+1)/len(values),color=COL[j],label=f'Day {d}')
 axs[1].set_xlabel('Initial scaled design condition number');axs[1].set_ylabel('Cumulative proportion');axs[1].legend(fontsize=8);fig.suptitle('Natural observed geometry: 8,640 accepted epoch preparations');save(fig,'F2_visibility_and_conditioning')
 q=read('QR_CENTRED_COORDINATES.csv');fig,axs=plt.subplots(4,1,figsize=(7.2,7),sharex=True,layout='constrained')
 for day,col in zip([1,2,3],COL[:3]):
  rr=[r for r in q if int(r['day'])==day];t=[(int(r['epoch'][11:13])*3600+int(r['epoch'][14:16])*60+int(r['epoch'][17:19]))/3600+24*(day-1) for r in rr]
  for ax,key in zip(axs,['eastCentred_m','northCentred_m','upCentred_m','rawRMS_m']):ax.plot(t,[num(r,key) for r in rr],lw=.55,color=col)
 for ax,label in zip(axs,['East (m)','North (m)','Up (m)','Raw residual RMS (m)']):ax.set_ylabel(label);ax.grid(alpha=.15)
 axs[-1].set_yscale('log');axs[-1].set_xlabel('GPS hours from 1 February 2016 00:00');axs[0].set_title('QR coordinates centred on each daily mean; scatter is not station movement');save(fig,'F3_coordinate_scatter_and_residuals')
 pairs=read('POSITION_CLOCK_PAIRS.csv');fig,axs=plt.subplots(1,2,figsize=(7.2,3.6),layout='constrained')
 for i,m in enumerate(M[1:],1):
  rr=[r for r in pairs if r['method']==m and yes(r,'mutuallyConverged')]
  for ax,key in zip(axs,['XYZDifference_m','clockDifference_ns']):
   vals=np.sort(np.abs([num(r,key) for r in rr]));positive=vals>0;z=int(sum(~positive));ax.plot(vals[positive],(np.arange(1,len(vals)+1)/len(vals))[positive],color=COL[i],label=f'{m}: n={len(vals)}, zero={z}')
 for ax,label in zip(axs,['3D coordinate disagreement from QR (m)','Absolute clock disagreement from QR (ns)']):ax.set_xscale('log');ax.set_xlabel(label);ax.set_ylabel('Cumulative proportion');ax.legend(fontsize=7);ax.grid(alpha=.15)
 fig.suptitle('Matched converged solutions: QR is an internal numerical reference');save(fig,'F4_matched_solver_agreement')
 fig,axs=plt.subplots(1,2,figsize=(7.2,3.6),layout='constrained')
 for i,m in enumerate(['PCG','LSQR']):
  vals=[int(num(r,'iterations')) for r in lin if r['method']==m];bins=sorted(set(vals));axs[0].plot(bins,[vals.count(n) for n in bins],'o-',color=COL[i+2],label=f'{m}, n={len(vals)}')
 axs[0].set_xlabel('Inner iterations per saved linear solve');axs[0].set_ylabel('Linear-solve count');axs[0].legend(fontsize=8)
 gs=[r for r in lin if r['method']=='Gauss-Seidel' and num(r,'iterations')>=500];cats=['Native + common\naccepted','Common accepted,\nnative failed','Common\nrejected'];counts=[sum(yes(r,'nativeConverged') and yes(r,'commonAccepted') for r in gs),sum(not yes(r,'nativeConverged') and yes(r,'commonAccepted') for r in gs),sum(not yes(r,'commonAccepted') for r in gs)];axs[1].barh(cats,counts,color=[COL[1],COL[2],COL[4]]);axs[1].set_xlabel('Capped linear-increment count');axs[1].set_title(f'Gauss–Seidel cap events: n={len(gs)}',fontsize=10);save(fig,'F5_native_and_common_diagnostics')
 hp=read('HIGH_PRECISION_VERIFICATION.csv');fig,ax=plt.subplots(figsize=(5.4,4.3),layout='constrained')
 for i,m in enumerate(M):
  rr=[r for r in hp if r['method']==m];ax.scatter(np.maximum([num(r,'estimatedXYZ_m') for r in rr],1e-18),np.maximum([num(r,'verifiedXYZ_m') for r in rr],1e-18),s=11,alpha=.45,color=COL[i],label=f'{m} n={len(rr)}')
 ax.axhline(1e-4,c='black',ls='--',lw=.8);ax.axvline(1e-4,c='black',ls='--',lw=.8);ax.set(xscale='log',yscale='log',xlabel='Common estimated XYZ discrepancy (m)',ylabel='Independent same-system XYZ discrepancy (m)');ax.legend(fontsize=8);ax.set_title('Purposive saved-linear-system verification\nZero values plotted at display floor 10⁻¹⁸ m; no external truth',fontsize=10);save(fig,'F6_high_precision_diagnostics')
 obs=read('ANOMALY_OBSERVATIONS.csv');fig,axs=plt.subplots(2,2,figsize=(7.2,5.3),layout='constrained')
 for j,epoch in enumerate(sorted({r['epoch'] for r in obs})):
  rr=[r for r in obs if r['epoch']==epoch];labels=[r['satellite'] for r in rr]
  for ax,key,label in zip(axs[j],['P2minusP1_m','postfitResidual_m'],['P2 − P1 (m)','QR post-fit residual (m)']):ax.bar(labels,[num(r,key) for r in rr],color=[COL[4] if r['satellite'] in ['G23' if j==0 else 'G20'] else COL[0] for r in rr]);ax.set_ylabel(label);ax.set_title(epoch+' GPS',fontsize=9);ax.tick_params(axis='x',labelsize=7)
 fig.suptitle('Two historical anomaly epochs, unscreened current model');save(fig,'F7_anomalous_observations')
 fig,ax=plt.subplots(figsize=(6,3.4),layout='constrained');vals=[[num(r,'upClockCorrelation') for r in a if r['method']=='QR' and int(num(r,'day'))==d] for d in [1,2,3]];ax.boxplot(vals,tick_labels=['1 February','2 February','3 February'],showfliers=False);ax.set_ylabel('Conditional Up–clock-range correlation');ax.set_title('QR parameter-covariance correlation, not empirical error correlation');ax.grid(axis='y',alpha=.2);save(fig,'F8_conditional_up_clock_correlation')
 fig,ax=plt.subplots(figsize=(7.2,3.4),layout='constrained')
 for day,col in zip([1,2,3],COL[:3]):
  rr=[r for r in q if int(r['day'])==day];t=[(int(r['epoch'][11:13])*3600+int(r['epoch'][14:16])*60+int(r['epoch'][17:19]))/3600+24*(day-1) for r in rr];ax.plot(t,[num(r,'clockRange_m') for r in rr],lw=.65,color=col,label=f'Day {day}')
 ax.set_xlabel('GPS hours from 1 February 2016 00:00');ax.set_ylabel('Estimated receiver-clock range (m)');sec=ax.secondary_yaxis('right',functions=(lambda x:x/299792458*1e9,lambda x:x*299792458/1e9));sec.set_ylabel('Equivalent clock offset (ns)');ax.set_title('QR clock parameter: 8,640 epochs; no independent clock reference');ax.legend(ncol=3,fontsize=8);ax.grid(alpha=.15);save(fig,'F9_receiver_clock_parameter')
 print('Nine observed-data publication figures exported as PNG/SVG.')
if __name__=='__main__':main()
