"""Publication summaries, plots and manuscript replacement text from frozen QC."""
from pathlib import Path
import csv,json,hashlib,shutil,sys
from collections import Counter
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent;ROOT=P.parents[1];B=ROOT/'results/jgst_phase2b_analysis_20261211'
sys.path.insert(0,str(P));from qc import read,out,col,sha
def external(p):return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
def write(n,s):(P/n).write_text(s.strip()+'\n',encoding='utf-8')
def table(rows,keys):
 def v(r,k):
  x=r[k]
  if x is None:return '—'
  if isinstance(x,int):return format(x,',')
  if isinstance(x,float):return f'{x:.6g}'
  return str(x)
 return '| '+' | '.join(a for a,b in keys)+' |\n| '+' | '.join('---' for _ in keys)+' |\n'+'\n'.join('| '+' | '.join(v(r,b) for a,b in keys)+' |' for r in rows)
def main():
 status=json.loads((P/'QC_FINAL_STATUS.json').read_text());fr=json.loads((P/'EVALUATION_RULES_FROZEN.json').read_text());model=fr['model'];s=model['sigma_m'];obs=read('OBSERVATION_QC_LEDGER.csv');eps=read('EPOCH_QC_LEDGER.csv');daily=read('DAY_RESIDUAL_STATISTICS.csv');counts=read('DAILY_FLAG_AND_AVAILABILITY_COUNTS.csv');gates=read('VALIDATION_GATES.csv');el=read('ELEVATION_DIAGNOSTICS.csv');ac=read('SATELLITE_TEMPORAL_CORRELATIONS.csv');anom=read('ANOMALY_QC_DETAILS.csv');boot=read('CALIBRATION_SCALE_UNCERTAINTY.csv');blocks=read('CALIBRATION_BLOCK_SCALES.csv')
 # Association summaries use the accepted Phase2B census, without new solves.
 geometry={r['epochIndex']:r for r in external(B/'FULL_GEOMETRY.csv')};gs=[r for r in external(B/'FULL_ATTEMPT_RESULTS.csv') if r['method']=='Gauss-Seidel'];assoc=[]
 for day in ['pooled','1','2','3']:
  for ns in ['all']+[str(x) for x in range(6,13)]:
   group=[r for r in gs if (day=='pooled' or int(float(r['day']))==int(day)) and (ns=='all' or int(float(r['observations']))==int(ns))]
   if not group:continue
   cond=np.array([float(geometry[str(int(float(r['epochIndex'])))]['conditionScaled']) for r in group]);ok=np.array([r['converged']=='True' for r in group]);assoc.append(dict(day=day,satellites=ns,attempts=len(group),converged=int(sum(ok)),failed=int(sum(~ok)),convergedPercent=100*float(np.mean(ok)),medianScaledCondition=float(np.median(cond)),p95ScaledCondition=float(np.quantile(cond,.95)),medianConditionConverged=float(np.median(cond[ok])) if any(ok) else None,medianConditionFailed=float(np.median(cond[~ok])) if any(~ok) else None))
 out('GS_GEOMETRY_ASSOCIATIONS.csv',assoc)
 # Descriptive bias and working-null crossing summaries, not null validation p-values.
 biases=[];testcounts=[];arcBias=[]
 for day in [1,2,3]:
  oo=[r for r in obs if int(r['day'])==day];ee=[r for r in eps if int(r['day'])==day]
  for sat in sorted({r['satellite'] for r in oo}):
   rr=[r for r in oo if r['satellite']==sat];zz=col(rr,'z');biases.append(dict(day=day,satellite=sat,observations=len(rr),medianZ=float(np.median(zz)),meanZ=float(np.mean(zz)),p95AbsZ=float(np.quantile(abs(zz),.95)),maximumAbsZ=float(max(abs(zz)))))
   for block in sorted({int(r['block15']) for r in rr}):
    sub=[r for r in rr if int(r['block15'])==block];vv=col(sub,'z');arcBias.append(dict(day=day,satellite=sat,block15=block,observations=len(sub),medianZ=float(np.median(vv)),meanZ=float(np.mean(vv)),interpretation='descriptive satellite/time-block location; not a calibrated bias significance test'))
  for df in sorted({int(r['df']) for r in ee}):
   rr=[r for r in ee if int(r['df'])==df];pp=col(rr,'nominalGlobalP')
   testcounts.append(dict(day=day,residualDf=df,epochs=len(rr),nominalPBelow005=int(sum(pp<.05)),nominalPBelow001=int(sum(pp<.01)),nominalPBelow0001=int(sum(pp<.001)),nominalFamilyThresholdCrossings=int(sum(pp<model['nominalGlobalPThreshold'])),interpretation='working-model threshold crossings; genuine error/null labels unknown'))
 out('SATELLITE_RESIDUAL_BIAS_DIAGNOSTICS.csv',biases);out('SATELLITE_BLOCK_BIAS_DIAGNOSTICS.csv',arcBias);out('NOMINAL_GLOBAL_TEST_DIAGNOSTICS.csv',testcounts)
 # Directly reconcile all inactive masks and every composite observation identity.
 masks=read('CANDIDATE_OBSERVATION_MASKS.csv');assert len(masks)==76338 and len({(r['epochIndex'],r['observationID']) for r in masks})==76338 and all(r['keep']=='True' and r['active']=='False' for r in masks)
 assert sum(int(r['converged']) for r in assoc if r['day'] in ['1','2','3'] and r['satellites']=='all')==7174
 C=['#183E59','#008F90','#B8841D'];plt.rcParams.update({'font.size':10,'axes.titlesize':11,'axes.labelsize':10,'legend.fontsize':9,'figure.titlesize':12,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})
 figdir=P/'JGST_PHASE2C_PUBLICATION_FIGURES';figdir.mkdir(exist_ok=True);prev=P/'figure_previews';prev.mkdir(exist_ok=True)
 def save(fig,name):
  fig.savefig(figdir/(name+'.png'),dpi=300);fig.savefig(figdir/(name+'.svg'));fig.savefig(prev/(name+'.png'),dpi=120);plt.close(fig)
 fig,ax=plt.subplots(1,2,figsize=(11,4.2),layout='constrained');ax[0].plot(np.arange(96)/4,col(blocks,'robustScale_m'),color=C[0],lw=1.3);ax[0].axhline(s,color=C[1],ls='--',label=f'Pooled scale {s:.4f} m');ax[0].set(xlabel='Calibration day GPS hour, 1 February 2016',ylabel='Robust adjusted-residual scale (m)',title='96 predeclared 15-minute blocks');ax[0].legend();x=col(boot,'blockMinutes');mid=col(boot,'bootstrapMedian_m');ax[1].errorbar(x,mid,yerr=[mid-col(boot,'lower025_m'),col(boot,'upper975_m')-mid],fmt='o',color=C[0],capsize=5);ax[1].axhline(s,color=C[1],ls='--');ax[1].set(xlabel='Bootstrap block duration (minutes)',ylabel='Working scale interval (m)',title='2.5–97.5 percentiles; 1,000 block resamples');fig.suptitle('Calibration residual/model scale under relative weights');save(fig,'C1_calibration_scale')
 fig,ax=plt.subplots(1,2,figsize=(11,4.3),layout='constrained');q=np.linspace(.005,.995,199);nq=stats.norm.ppf(q)
 for d in [1,2,3]:
  z=col([r for r in obs if int(r['day'])==d],'z');ax[0].plot(nq,np.quantile(z,q),color=C[d-1],label=f'Day {d}, n={len(z):,}');rr=[r for r in el if int(r['day'])==d];ax[1].plot([(float(r['lowerElevation_deg'])+float(r['upperElevation_deg']))/2 for r in rr],col(rr,'scaleRatio'),'o-',color=C[d-1],label=f'Day {d}')
 ax[0].plot([-3,3],[-3,3],'k--',lw=.8);ax[0].set(xlabel='Standard normal quantile',ylabel='Leverage-adjusted residual / calibration scale',title='Marginal quantiles; no independent-sample test');ax[0].legend();ax[1].axhline(1,color='gray',ls='--',lw=.8);ax[1].set(xlabel='Elevation-bin midpoint (degrees)',ylabel='Bin robust scale / pooled calibration scale',title='Elevation dependence remains');ax[1].legend();fig.suptitle('Calibration, validation and frozen non-blinded evaluation');save(fig,'C2_predictive_residual_behaviour')
 fig,ax=plt.subplots(1,2,figsize=(11,4.2),layout='constrained')
 for d in [1,2,3]:
  rr=[r for r in ac if int(r['day'])==d];lags=sorted({int(r['lagSeconds']) for r in rr});ax[0].plot(np.array(lags)/60,[np.median([abs(float(r['correlation'])) for r in rr if int(r['lagSeconds'])==lag]) for lag in lags],'o-',color=C[d-1],label=f'Day {d}')
 ax[0].set(xlabel='Satellite time-series lag (minutes)',ylabel='Median absolute within-satellite correlation',title='Only matching satellite/lag pairs');ax[0].legend();x=np.arange(3);ax[1].bar(x-.18,col(counts,'globalReviewEpochs'),width=.35,color=C[0],label='Global review flag');ax[1].bar(x+.18,col(counts,'localReviewEpochs'),width=.35,color=C[1],label='At least one local review flag');ax[1].set(xticks=x,xticklabels=['1 Feb','2 Feb','3 Feb'],ylabel='Flagged epochs / 2,880 per day',title='Descriptive review flags, not proven gross errors');ax[1].legend();fig.suptitle('Temporal diagnostics and review outcomes; no exclusions');save(fig,'C3_dependence_and_flags')
 fig,ax=plt.subplots(2,2,figsize=(11,7),layout='constrained')
 for j,(clock,sat) in enumerate([('11:19:30','G23'),('20:19:30','G20')]):
  rr=[r for r in obs if r['epoch']==f'2016-02-03 {clock}'];xx=np.arange(len(rr));co=[C[2] if r['satellite']==sat else C[0] for r in rr];ax[j,0].bar(xx,col(rr,'z'),color=co);ax[j,0].axhline(model['empiricalLocalThreshold'],color='gray',ls='--');ax[j,0].axhline(-model['empiricalLocalThreshold'],color='gray',ls='--');ax[j,0].set(xticks=xx,xticklabels=[r['satellite'] for r in rr],ylabel='Adjusted residual / calibration scale',title=f'3 February {clock} GPS: {sat} labelled');ax[j,1].bar(xx,col(rr,'residualCofactor'),color=co);ax[j,1].axhline(.1,color='gray',ls='--',label='Identification safeguard');ax[j,1].set(xticks=xx,xticklabels=[r['satellite'] for r in rr],ylabel='Residual cofactor 1 − leverage',ylim=(0,1),title='Residual detectability varies with geometry');ax[j,1].legend()
 fig.suptitle('Known historical anomalies: frozen review, no forced identification');save(fig,'C4_historical_anomaly_diagnostics')
 power=read('CONDITIONAL_DETECTION_POWER.csv');fig,ax=plt.subplots(figsize=(8.8,4.5),layout='constrained')
 for delta,color in zip([3,10,30,100],['#536E83',C[0],C[1],C[2]]):
  rr=[r for r in power if int(r['assumedIFBias_m'])==delta];ax.plot([(float(r['residualCofactorLower'])+float(r['residualCofactorUpper']))/2 for r in rr],col(rr,'conditionalMedianLocalPower'),'o-',color=color,label=f'Assumed IF bias {delta} m')
 ax.set(xlabel='Residual-cofactor bin midpoint (1 − leverage)',ylabel='Conditional median local detection probability',ylim=(-.03,1.03),title='Working Gaussian model only; not measured identification performance');ax.legend();save(fig,'C5_conditional_detection_sensitivity')
 # Compact publication workbook inputs; full data stay in supporting CSV.
 tables=[]
 def tab(name,title,source,headers,rows,note):tables.append(dict(name=name,title=title,source=source,headers=headers,rows=rows,note=note))
 tab('Outcomes','Review flags and retained observations','DAILY_FLAG_AND_AVAILABILITY_COUNTS.csv',['Day','Epochs','Observations','Global flags','Local-flag epochs','Review eligible','Actual exclusions'],[[int(r[k]) for k in ['day','epochs','observations','globalReviewEpochs','localReviewEpochs','reviewExclusionEligibleEpochs','actualExclusions']] for r in counts],'Flag-only. All candidate masks are inactive; observations are retained.')
 tab('Calibration','Calibration-day residual/model scale','CALIBRATION_SCALE_UNCERTAINTY.csv',['Block minutes','Blocks','Resamples','Scale (m)','Lower 2.5% (m)','Upper 97.5% (m)'],[[float(r[k]) for k in ['blockMinutes','blocks','replicates','sigmaEstimate_m','lower025_m','upper975_m']] for r in boot],'Block-bootstrap intervals are working uncertainty summaries, not certified coverage.')
 tab('Validation','Central model-adequacy checks on 2 February','VALIDATION_GATES.csv',['Diagnostic','Value','Lower','Upper','Passed'],[[r['gate'],float(r['value']),float(r['lower']),float(r['upper']),r['passed']] for r in gates],'Central checks passed; rare-tail and predictive covariance validity remain unestablished.')
 tab('Residuals','Residual distributions under the frozen calibration','DAY_RESIDUAL_STATISTICS.csv',['Day','Observations','Scale (m)','Scale ratio','Median z','P95 |z|','P99 |z|','Fraction |z| > 3'],[[float(r[k]) for k in ['day','observations','robustScale_m','scaleRatio','medianZ','p95AbsZ','p99AbsZ','fractionAbsZOver3']] for r in daily],'Each day has 2,880 epochs. Within-epoch residual dependence is retained.')
 sr=read('FLAG_COUNTS_BY_SATELLITE.csv');tab('Satellites','Observation flags by day and satellite','FLAG_COUNTS_BY_SATELLITE.csv',['Day','Satellite','Observations','Local flags','Nominal flags','Unique review ID','Review eligible'],[[int(r['day']),r['satellite']]+[int(r[k]) for k in ['observations','localReviewFlags','nominalLocalFlags','uniqueReviewIdentifications','reviewExclusionEligible']] for r in sr],'Counts describe threshold crossings. True gross-error labels are unavailable.')
 metrics=[('P2 minus P1 (m)','P2minusP1_m'),('Raw residual (m)','residual_m'),('Leverage-adjusted residual (m)','adjustedResidual_m'),('Adjusted / calibration scale','z'),('Leverage','leverage'),('Residual cofactor','residualCofactor'),('Empirical global flag','globalReviewFlag'),('Empirical local flag','localReviewFlag'),('Unique review identification','uniqueReviewIdentification'),('Review exclusion eligible','reviewExclusionEligible'),('Statistical exclusion eligible','statisticalExclusionEligible')]
 tab('Anomalies','Known anomalies in the frozen evaluation','ANOMALY_QC_DETAILS.csv',['Quantity','G23 11:19:30 GPS','G20 20:19:30 GPS'],[[label]+[float(r[k]) if k in ['P2minusP1_m','residual_m','adjustedResidual_m','z','leverage','residualCofactor'] else r[k] for r in anom] for label,k in metrics],'3 February 2016. Not blinded. Neither satellite was used to choose thresholds.')
 ar=[r for r in assoc if r['day']!='pooled'];tab('GS geometry','Gauss–Seidel convergence and natural geometry','GS_GEOMETRY_ASSOCIATIONS.csv',['Day','Satellites','Attempts','Converged','Failed','Percent','Median condition'],[[int(r['day']),r['satellites'],r['attempts'],r['converged'],r['failed'],r['convergedPercent'],r['medianScaledCondition']] for r in ar],'Phase2B Policy A. Associations do not establish causal effects.')
 (P/'WORKBOOK_TABLES.json').write_text(json.dumps(tables,indent=2))
 # Publication handover is one consolidated report, not repeated execution audits.
 ct=table([{k:int(v) for k,v in r.items()} for r in counts],[('Day February 2016','day'),('Epochs','epochs'),('Observations','observations'),('Global review flags','globalReviewEpochs'),('Local-flag epochs','localReviewEpochs'),('Review-eligible epochs','reviewExclusionEligibleEpochs'),('Exclusions','actualExclusions')])
 dt=table([{k:float(v) for k,v in r.items()} for r in daily],[('Day','day'),('Robust scale m','robustScale_m'),('Scale/calibration','scaleRatio'),('Median z','medianZ'),('P95 absolute z','p95AbsZ'),('P99 absolute z','p99AbsZ'),('Fraction absolute z > 3','fractionAbsZOver3')])
 at=table([{k:float(v) if k in ['P2minusP1_m','residual_m','z','leverage','residualCofactor'] else v for k,v in r.items()} for r in anom],[('Epoch GPS','epoch'),('Satellite','satellite'),('P2−P1 m','P2minusP1_m'),('Raw residual m','residual_m'),('Adjusted/scale','z'),('Leverage','leverage'),('Global review','globalReviewFlag'),('Local review','localReviewFlag'),('Unique review ID','uniqueReviewIdentification')])
 gsd=[r for r in assoc if r['day'] in ['1','2','3'] and r['satellites']=='all'];free=shutil.disk_usage(ROOT).free
 write('JGST_PHASE2C_SCIENTIFIC_HANDOVER.md',f'''# Phase 2C scientific handover

**Decision: completed as qualified flag-only QC. No observations were excluded, no masks activated and no Phase 2D solver experiment executed.** The calibrated central residual scale transfers reasonably to 2 February; all nine predeclared central adequacy gates pass. That is not validation of the known-covariance Gaussian tails required by very small familywise thresholds. The validation fraction |z| > 3 is {float(daily[1]['fractionAbsZOver3']):.6f}, compared with {2*stats.norm.sf(3):.6f} under a standard normal marginal. This heavier observed tail, fitted-scale uncertainty, elevation effects, possible model error and limited three-day evidence prevent an unqualified automatic-exclusion claim. Central adequacy is not labelled a failed test.

Approved journal title: **Numerical Solver Reliability for Single Station GPS Code Positioning: Conditioning and Stopping Diagnostics at CGGN, Nigeria**. The separate thesis title, aim and objectives remain unchanged.

## Data and chronology

The analysis uses the saved, converged QR terminal residuals/Jacobians, frozen relative weights, raw P1/P2 and accepted observation identities from Phase 2B. All 8,640 observation epochs and 76,338 accepted satellite records were assessed. The baseline 81,473 input candidates included earlier availability/elevation/product exclusions; the present QC introduced none. Each day contributes 2,880 epochs, with 25,643, 26,046 and 24,649 accepted records, respectively. No original products, numerical tolerances, solver algorithms or corrections were changed. The final QR/SVD residual projectors agree within the extraction diagnostics; rank is four at every epoch.

The protocol was written before fitting day 1. `CALIBRATION_FROZEN.json` freezes the day-1 model before day-2 extraction. `EVALUATION_RULES_FROZEN.json` freezes the rules at {fr['frozenUTC']} before day-3 extraction/evaluation. It records the source/configuration/input identities. The two day-3 historical anomalies were already known from earlier work: this is frozen-rule **non-blinded evaluation**, not blinded discovery. They did not select thresholds, scale, gates or temporal blocks. No changes were made after day-2 validation or after examining day-3 QC outcomes.

## Residual model and detection principles

For a final physical Jacobian A, residual vector r and relative W = diag(w), take Aw = sqrt(W) A = QR and M = I − QQᵀ. Leverage is hᵢ = 1 − Mᵢᵢ. Under the provisional model Cov(e) = σ²W⁻¹, the whitened residual covariance is σ²M and raw residual covariance is σ²W⁻¹/² M W⁻¹/². The score uᵢ = sqrt(wᵢ) rᵢ / sqrt(Mᵢᵢ) has units of metres; zᵢ = uᵢ/σ is dimensionless. No same-epoch fitted variance was inserted into a known-scale chi-square null. A small residual cofactor means limited gross-error detectability, not a sound observation.

Detection, identification and adaptation are distinct steps. A significant overall departure need not uniquely identify a satellite. The residual-signature correlation Mᵢⱼ/sqrt(MᵢᵢMⱼⱼ) diagnoses alternative hypotheses that are difficult to separate. The procedure retains an ambiguous decision instead of automatically dropping the largest residual. This follows the DIA/data-snooping distinction between detectability and identifiability ([Zaminpardaz and Teunissen, 2019](https://link.springer.com/article/10.1007/s00190-018-1141-3)). Post-selection inference must include the testing/adaptation step; a refitted residual distribution is not fresh untouched data ([Teunissen, 2018](https://gnss.curtin.edu.au/wp-content/uploads/sites/21/2017/07/Teunissen2017Distributional.pdf)).

## Calibration and validation

Day 1 alone gives σ̂ = median(|u|)/Φ⁻¹(0.75) = **{s:.9f} m**. This is a robust, normal-consistency residual/model scale in the existing relative-weight system, not the raw code-noise standard deviation or an external uncertainty calibration. Fifteen-minute blocks were predetermined. The 15-, 30- and 60-minute block-bootstrap intervals use 1,000 resamples each, seed 20261211; their dependence/stationarity assumptions are explicitly qualified. The widest working interval is {float(boot[-1]['lower025_m']):.6f}–{float(boot[-1]['upper975_m']):.6f} m. No calibration records were removed because of their residual size.

{dt}

Validation scale is **{float(daily[1]['robustScale_m']):.9f} m**, {100*(float(daily[1]['scaleRatio'])-1):.3f}% above calibration. Detailed gate results, elevation strata, satellite medians and lagged correlations are supplied. The validation elevation-bin scale ratios span {min(float(r['scaleRatio']) for r in el if int(r['day'])==2):.3f}–{max(float(r['scaleRatio']) for r in el if int(r['day'])==2):.3f}; a single scale does not remove this heterogeneity. Marginal quantiles and descriptive tail counts are reported instead of invalid independent-sample normality-test p-values. Low median lag correlation does not establish independence; individual satellites/lags and longer blocks are retained.

## Frozen flags, nominal tests and multiplicity

Two complementary outputs are kept separate. Review flags use the **95th empirical percentile of the 96 calibration 15-minute block maxima**, with the higher order statistic: local |z| > **{model['empiricalLocalThreshold']:.9f}**, global WSS/(df σ̂²) > **{model['empiricalGlobalThreshold']:.9f}**. These thresholds describe unusual departures relative to the calibration day. They are not distribution-free, not a proven familywise error rate and not a diagnosis that every flagged record is a blunder. Reusing day 1 reports in-sample calibration flags, not independent validation.

For qualified sensitivity diagnostics only, a nominal family budget 0.01 is split 0.005 global/0.005 local over 8,640 epochs, at most 12 satellite tests and two reserved testing looks. Using the conservative working scale {model['sigmaConservativeWorking_m']:.9f} m gives nominal global p < {model['nominalGlobalPThreshold']:.9g}, local two-sided p < {model['nominalLocalPThreshold']:.9g}, or |z_working| > {model['nominalLocalZThreshold']:.6f}. WSS/σ² has a chi-square(df) law only under the specified fixed linear/Gaussian covariance assumptions. These p-values remain working-model diagnostics; the fitted/uncertain scale does not become known variance. Bonferroni's union bound does not require independent tests, but it requires valid marginal p-values. Temporal dependence affects calibration/uncertainty assessment; it alone does not invalidate a valid epoch-level marginal null. Three days cannot empirically verify these extreme-tail claims.

{ct}

Satellite-specific counts and all epoch/observation denominators are in the supporting ledgers. Genuine gross-error truth is unavailable, so threshold crossings are not labelled empirical false-alarm or correct-identification rates.

## Identification, safeguards and candidate masks

An exploratory review identification requires an overall review flag and exactly one local review candidate. It is withheld if residual-signature correlation is at least 0.95 or that observation has residual cofactor below 0.1. These are conservative review safeguards, not calibrated misidentification probabilities. Removal eligibility additionally requires at least seven observations before, at least six after, rank four and residual df at least two after a hypothetical omission; at most one could be removed. Six-satellite epochs cannot pass the removal guard. The extra statistical-validity gate remains false, so **all 76,338 candidate mask rows retain their observation and active=false**. Review-eligible does not mean statistically authorised exclusion.

`EXCLUSION_REVIEW_LEDGER.csv` preserves every reviewed observation, reasons, before/after candidate membership counts and hypothetical deletion rank. Its omission shifts/refitted residuals are **same-linearisation QR influence calculations** on the saved system, not newly executed nonlinear positioning or proof of improved accuracy. No second post-selection test is treated as an independent observation. No original record is deleted or reweighted.

## Known G23/G20 evaluation details

{at}

P2−P1 is ancillary and was not assumed zero-centred. Ionospheric and hardware contributions can exist. The full ledger gives every competing satellite score and ambiguity decision. Neither anomaly was forced to be uniquely identified, excluded or classified as an externally measured coordinate error. Both are retained. Numerical accuracy of the Phase 2B solutions and observation contamination remain different questions.

## Detection sensitivity and limitations

For an assumed single IF-code bias δ, the working local normal mean shift is δ sqrt(wᵢ Mᵢᵢ)/σ. Conditional local detection curves for assumed 3, 10, 30 and 100 m biases are supplied by cofactor strata. They are analytical Gaussian-model illustrations, not injected field observations, empirically validated power or correct-identification probability. Low redundancy, high leverage, correlated signatures and errors in the model column space can impair or prevent detection. Multi-observation errors can mask or swamp alternatives. No robust-estimation or observation-model modification was silently substituted.

## Gauss–Seidel daily associations

{table(gsd,[('Day','day'),('Attempts','attempts'),('Converged','converged'),('Failed','failed'),('Median scaled condition','medianScaledCondition'),('Median condition, converged','medianConditionConverged'),('Median condition, failed','medianConditionFailed')])}

The Phase 2B daily convergence counts remain **2,418, 2,430 and 2,326**. Results are also stratified by six to twelve accepted satellites. These associations are descriptive and confounded by elevation distribution, weighting, geometry and trajectory; satellite count alone and condition number alone are not assigned causal explanations. The unchanged native/common Policy A determines failure classifications. No rejected trajectory was promoted to convergence.

## Manuscript and reviewer work

The new working manuscript replacements use “8,640 observation epochs” throughout. The accepted Phase 2B original and submitted DOCX remain unchanged. High-precision coverage is stated as **1,062 of 85,503 stored linear solves across 111 of 8,640 epochs**. No false acceptance was found within that selected scope; 58 joint-policy false rejections are adequate un-applied linear increments, not complete nonlinear convergence. The F6 caption now explicitly says it displays XYZ discrepancy, while joint classification also requires the clock-range benchmark of 0.0001 m. New narrative separates full naturally observed results, artificial-system mechanisms, observation QC and external accuracy. A verified literature synthesis and restructuring/replacement text are included; the final journal DOCX, final numbering/reference integration and remaining experimental requirements are not claimed complete.

Each of the 35 reviewer rows now has comment-specific evidence and a bounded completion status. QC is partially addressed with actual calibration/validation/evaluation and the honest flag-only result; a statistically validated screened comparison is not falsely marked complete. Realistic obstruction, external reference compatibility, final manuscript integration and approved public release remain outstanding.

## Resources and next decision

Available space at report generation: **{free/1e9:.3f} GB ({free:,} bytes)**. The original Phase 2B run remains retained. The 30 GB full-processing admission guard and 2 GB runtime reserve are unchanged; the QC analysis did not require MATLAB or the full solver controller. Plan at least 4 GB for any later screened/QC branch plus independent analysis overhead while retaining the unscreened evidence and 30 GB recovery headroom. Fresh space is recorded in final package provenance.

**No MATLAB command is necessary for this Phase 2C analysis.** Do not activate the all-retained inactive masks merely to repeat the unscreened experiment. Scientific review should decide whether the qualified flag-only finding is sufficient for the revision or whether a separately justified predictive noise/tail model and independent calibration evidence are required before exclusion. Any Phase 2D five-method screened experiment requires separate authorisation and a hash-frozen approved mask/configuration. External geodetic accuracy remains unassessed.

## Files

- `JGST_PHASE2C_PUBLICATION_TABLES.xlsx` and five PNG/SVG publication figures in `JGST_PHASE2C_PUBLICATION_FIGURES.zip`.
- `JGST_PHASE2C_SUPPORTING_RESULTS.zip`, including full QC/mask/exclusion ledgers, frozen configuration identities, reference sources and reproducible scripts.
- `JGST_REVIEWER_RESPONSE_MATRIX.csv`, with the original reviewer concerns preserved.
- `JGST_MANUSCRIPT_RESTRUCTURING_AND_REPLACEMENTS.md`, `JGST_MANUSCRIPT_RESULTS_CORRECTED.md` and `LITERATURE_SYNTHESIS.md`.
''')
 write('FIGURE_CAPTIONS.md','''# Phase 2C publication figure captions

C1. Calibration-day robust adjusted-residual scales by predeclared 15-minute block, and working block-bootstrap scale intervals. All 2,880 calibration epochs and 25,643 accepted observations are included. The scale combines noise and residual model error under relative weights. Interval coverage is not certified under unverified block independence.

C2. Marginal residual quantiles and elevation-stratified robust scale ratios. Day 1 calibrates, day 2 validates, and day 3 is frozen-rule non-blinded evaluation. Within-epoch and temporal dependence preclude an ordinary independent-sample interpretation. A close central fit does not validate extreme tails.

C3. Median absolute within-satellite lag correlations and descriptive review-flag counts. Each day contains 2,880 epochs. Only matching satellite/lag pairs contribute to correlations. Review flags use calibration block maxima and are not proven blunders or verified false-alarm probabilities.

C4. Leverage-adjusted residual scores and residual cofactors for all satellites at the two known 3 February anomaly epochs. Dashed score lines are frozen empirical review thresholds; a cofactor of 0.1 is a conservative identification safeguard. No satellite was removed or forced to be uniquely identified.

C5. Conditional local detection probability under an assumed independent Gaussian model and the conservative working scale, for four assumed ionosphere-free code-bias magnitudes. Bin summaries retain observed weights/cofactors. This is an analytical sensitivity illustration, not measured gross-error identification performance or a controlled injection experiment.

Correction to Phase2B F6 for the working manuscript: the horizontal common estimate and vertical independently verified discrepancy are XYZ position-vector norms in metres. The joint acceptance classification additionally requires absolute clock-range discrepancy ≤ 0.0001 m. Figure F6 alone cannot establish the joint decision. Both axes concern the same saved linearised systems, not external station-coordinate truth.
''')
 report=P/'JGST_PHASE2C_SCIENTIFIC_HANDOVER.md';text=report.read_text(encoding='utf-8')
 text=text.replace('Central adequacy is not labelled a failed test.','Central adequacy is not labelled a failed test. Heavy marginal tails may reflect real contamination as well as stochastic or functional misspecification; they do not alone prove that a Gaussian inlier model is false. The present evidence does not distinguish those explanations sufficiently to certify the proposed extreme-tail exclusion probabilities.')
 text=text.replace('These associations are descriptive and confounded','Pooled median scaled condition is 8.02149 among converged attempts and 11.03468 among failed attempts. Satellite-count associations are not monotone: 79/125 six-satellite attempts (63.20%) converged, compared with 517/1,042 seven-satellite attempts (49.62%). These associations are descriptive and confounded')
 text=text.replace('Low redundancy, high leverage, correlated signatures','The power bins retain their different observed weights, so their curves need not be monotone in cofactor and do not isolate leverage causally. Low redundancy, high leverage, correlated signatures')
 text=text.replace('Satellite-specific counts and all epoch/observation denominators','SATELLITE_BLOCK_BIAS_DIAGNOSTICS.csv also records descriptive satellite-specific location shifts within each predeclared temporal block; those shifts are not assigned significance using an independent-sample test. Satellite-specific counts and all epoch/observation denominators')
 report.write_text(text,encoding='utf-8')
 print('Publication summaries, plots and workbook inputs written.')
if __name__=='__main__':main()
