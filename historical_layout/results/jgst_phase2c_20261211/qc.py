"""Chronological, method-independent saved-system QC; never activates masks."""
from pathlib import Path
import csv,json,hashlib,sys,pickle,time
from datetime import datetime,timezone
from collections import Counter
import numpy as np
from scipy import stats
P=Path(__file__).resolve().parent
def read(n):return list(csv.DictReader((P/n).open(encoding='utf-8-sig',newline='')))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def out(n,rows):
 assert rows,n
 with (P/n).open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def dump(n,x):(P/n).write_text(json.dumps(x,indent=2)+'\n')
def col(rows,k):return np.array([float(r[k]) for r in rows])
def scale(u):return float(np.median(np.abs(u))/stats.norm.ppf(.75))
def protocol():return json.loads((P/'qc_protocol.json').read_text())
def load(day):return read(f'OBSERVATIONS_DAY{day}.csv'),read(f'EPOCHS_DAY{day}.csv')
def daystats(day,obs,eps,sigma):
 u=col(obs,'adjustedResidual_m');z=u/sigma;el=col(obs,'elevation_deg');bins=protocol()['elevationBinsDegrees'];rows=[]
 for i,(lo,hi) in enumerate(zip(bins[:-1],bins[1:])):
  v=u[(el>=lo)&(el<hi)]
  if len(v):rows.append(dict(day=day,lowerElevation_deg=lo,upperElevation_deg=min(90,hi),observations=len(v),robustScale_m=scale(v),scaleRatio=scale(v)/sigma,medianAdjustedResidual_m=float(np.median(v)),medianZ=float(np.median(v/sigma)),p95AbsZ=float(np.quantile(np.abs(v/sigma),.95))))
 ac=[]
 for sat in sorted({r['satellite'] for r in obs}):
  rr=[r for r in obs if r['satellite']==sat];by={int(r['epochIndex']):float(r['adjustedResidual_m']) for r in rr}
  for lag in [1,2,5,10,30,60,120]:
   pairs=np.array([(v,by[i+lag]) for i,v in by.items() if i+lag in by])
   if len(pairs)>=20:ac.append(dict(day=day,satellite=sat,lagEpochs=lag,lagSeconds=lag*30,pairs=len(pairs),correlation=float(np.corrcoef(pairs.T)[0,1])))
 localLag=[abs(r['correlation']) for r in ac if r['lagEpochs']==1]
 daily=dict(day=day,epochs=len(eps),observations=len(obs),robustScale_m=scale(u),scaleRatio=scale(u)/sigma,medianZ=float(np.median(z)),p95AbsZ=float(np.quantile(abs(z),.95)),p99AbsZ=float(np.quantile(abs(z),.99)),fractionAbsZOver196=float(np.mean(abs(z)>stats.norm.ppf(.975))),fractionAbsZOver3=float(np.mean(abs(z)>3)),medianAbsoluteSatelliteLag1Correlation=float(np.median(localLag)),minimumResidualCofactor=float(col(obs,'residualCofactor').min()),qNormal95Ratio=float(np.quantile(abs(z),.95)/stats.norm.ppf(.975)),relativeScaleToCalibration=scale(u)/sigma)
 return daily,rows,ac
def calibrate():
 c=protocol();obs,eps=load(1);u=col(obs,'adjustedResidual_m');blocks=col(obs,'block15').astype(int);sigma=scale(u);rng=np.random.default_rng(c['bootstrapSeed']);bootrows=[];blockrows=[]
 for b in range(96):
  v=u[blocks==b];blockrows.append(dict(day=1,block15=b,observations=len(v),robustScale_m=scale(v),medianAdjustedResidual_m=float(np.median(v))))
 for mins in c['bootstrapBlocksMinutes']:
  grouped=[u[blocks//(mins//15)==j] for j in range(1440//mins)];vals=[]
  for _ in range(c['bootstrapReplicates']):vals.append(scale(np.concatenate([grouped[j] for j in rng.integers(0,len(grouped),len(grouped))])))
  bootrows.append(dict(blockMinutes=mins,blocks=len(grouped),replicates=len(vals),sigmaEstimate_m=sigma,bootstrapMedian_m=float(np.median(vals)),lower025_m=float(np.quantile(vals,.025)),upper975_m=float(np.quantile(vals,.975)),interpretation='working block-bootstrap interval; between-block independence/stationarity not guaranteed'))
 sg=max(r['upper975_m'] for r in bootrows);globalScores=col(eps,'WSS')/col(eps,'df')/sigma**2
 z=abs(u)/sigma;mx=[]
 for b in range(96):mx.append(dict(block15=b,maxAbsZ=float(max(z[blocks==b])),maxGlobalReducedScore=float(max(globalScores[col(eps,'block15')==b]))))
 local=float(np.quantile([r['maxAbsZ'] for r in mx],c['empiricalBlockMaxQuantile'],method='higher'));glob=float(np.quantile([r['maxGlobalReducedScore'] for r in mx],c['empiricalBlockMaxQuantile'],method='higher'))
 ag=c['nominalGlobalAllocation']/(c['plannedEpochs']*c['reservedTestingLooks']);al=c['nominalLocalAllocation']/(c['plannedEpochs']*c['maximumSatellites']*c['reservedTestingLooks'])
 model=dict(protocolSHA256=sha(P/'qc_protocol.json'),analysisSourceSHA256=sha(Path(__file__)),frozenUTC=datetime.now(timezone.utc).isoformat(),calibrationDay=1,calibrationEpochs=2880,calibrationObservations=len(obs),sigma_m=sigma,sigmaConservativeWorking_m=sg,empiricalLocalThreshold=local,empiricalGlobalThreshold=glob,nominalGlobalPThreshold=ag,nominalLocalPThreshold=al,nominalLocalZThreshold=float(stats.norm.isf(al/2)),automaticExclusionEnabled=False,stochasticMeaning='relative-weight residual/model scale, not calibrated instrument noise or externally validated accuracy',inputLedgerSHA256=sha(P/'INPUTS_DAY1.csv'))
 out('CALIBRATION_BLOCK_SCALES.csv',blockrows);out('CALIBRATION_SCALE_UNCERTAINTY.csv',bootrows);out('CALIBRATION_BLOCK_MAXIMA.csv',mx);dump('CALIBRATION_FROZEN.json',model)
 print(json.dumps(model,indent=2))
def validate():
 c=protocol();model=json.loads((P/'CALIBRATION_FROZEN.json').read_text());assert model['analysisSourceSHA256']==sha(Path(__file__))
 obs,eps=load(2);daily,elev,ac=daystats(2,obs,eps,model['sigma_m']);g=c['centralValidationGates'];gates=[]
 def add(name,v,lo,hi):gates.append(dict(gate=name,value=v,lower=lo,upper=hi,passed=lo<=v<=hi,interpretation='descriptive model-adequacy gate; not a hypothesis-test significance level'))
 add('validation/calibration robust scale',daily['scaleRatio'],*g['day2ToDay1RobustScaleRatio']);add('absolute median validation z',abs(daily['medianZ']),0,g['absoluteDay2MedianStandardisedResidualMaximum']);add('normalised validation p95 abs(z)',daily['qNormal95Ratio'],0,g['maximumDay2Normalised95PercentileAbsResidual']);add('median absolute satellite lag1 correlation',daily['medianAbsoluteSatelliteLag1Correlation'],0,g['medianAbsoluteSatelliteLag1CorrelationMaximum'])
 for r in elev:
  if r['observations']>=200:add('elevation '+str(r['lowerElevation_deg'])+'-'+str(r['upperElevation_deg'])+' scale ratio',r['scaleRatio'],*g['elevationBinScaleRatioRange'])
 passed=all(r['passed'] for r in gates)
 # Empirical central adequacy cannot establish the very small nominal tails or
 # a known covariance with a fitted scale. No automatic exclusion is asserted.
 frozen=dict(model=model,calibrationIdentity=sha(P/'CALIBRATION_FROZEN.json'),validationInputIdentity=sha(P/'INPUTS_DAY2.csv'),protocolIdentity=sha(P/'qc_protocol.json'),analysisSourceIdentity=sha(Path(__file__)),frozenUTC=datetime.now(timezone.utc).isoformat(),centralGatesPassed=passed,failedGates=[r['gate'] for r in gates if not r['passed']],predictiveTailAndCovarianceValidityEstablished=False,mode='flag_only',automaticExclusionEnabled=False,candidateMasksActive=False,evaluationBlinded=False,knownAnomaliesUsedForTuning=False,selectionRule='empirical day1 block-max review flags; nominal Gaussian/chi-square tests reported as qualified sensitivity diagnostics only')
 out('VALIDATION_GATES.csv',gates);dump('VALIDATION_SUMMARY.json',daily);dump('EVALUATION_RULES_FROZEN.json',frozen);print(json.dumps(frozen,indent=2))
def evaluate():
 c=protocol();fr=json.loads((P/'EVALUATION_RULES_FROZEN.json').read_text());assert fr['analysisSourceIdentity']==sha(Path(__file__)) and fr['protocolIdentity']==sha(P/'qc_protocol.json');model=fr['model'];s=model['sigma_m'];sc=model['sigmaConservativeWorking_m'];allobs=[];alleps=[];days=[];elevs=[];acs=[];ledger=[];masks=[];cov=[];power=[]
 for day in [1,2,3]:
  obs,eps=load(day);daily,el,ac=daystats(day,obs,eps,s);days.append(daily);elevs+=el;acs+=ac
  with (P/f'RAW_DAY{day}.pkl').open('rb') as f:systems=pickle.load(f)
  by={}
  for r in obs:
   for k in ['adjustedResidual_m','residual_m','weight','leverage','residualCofactor','elevation_deg','P2minusP1_m']:r[k]=float(r[k])
   r['epochIndex']=int(r['epochIndex']);r['z']=r['adjustedResidual_m']/s;r['nominalConservativeZ']=r['adjustedResidual_m']/sc;r['nominalLocalP']=float(2*stats.norm.sf(abs(r['nominalConservativeZ'])));r['nominalLocalFlag']=r['nominalLocalP']<model['nominalLocalPThreshold'];r['localReviewFlag']=abs(r['z'])>model['empiricalLocalThreshold'];r['highLeverage']=r['residualCofactor']<c['minimumResidualCofactorForIdentification'];by.setdefault(r['epochIndex'],[]).append(r)
  for j,ep in enumerate(eps):
   ix=int(ep['epochIndex']);rr=by[ix];A,e,w,M,ids,sats,el,az=systems[j];m=len(rr);df=m-4;wss=float(ep['WSS']);G=wss/(df*s*s);pg=float(stats.chi2.sf(wss/sc**2,df));glob=G>model['empiricalGlobalThreshold'];nom=pg<model['nominalGlobalPThreshold'];loc=[k for k,r in enumerate(rr) if r['localReviewFlag']];den=np.sqrt(np.diag(M));C=M/den[:,None]/den[None,:]
   ep.update(globalReducedScore=G,globalReviewFlag=glob,nominalGlobalP=pg,nominalGlobalFlag=nom,localReviewFlags=len(loc),nominalLocalFlags=sum(r['nominalLocalFlag'] for r in rr),mode=fr['mode'])
   unique=bool(glob and len(loc)==1);candidate=loc[0] if unique else None;corrAmb=False
   if candidate is not None:corrAmb=any(abs(C[candidate,k])>=c['maximumAlternativeScoreCorrelation'] for k in range(m) if k!=candidate)
   for k,r in enumerate(rr):
    keep=np.arange(m)!=k;sv=np.linalg.svd((A*np.sqrt(w[:,None]))[keep],compute_uv=False);rankAfter=int(sum(sv>max(m-1,4)*np.finfo(float).eps*sv[0]));geometryEligible=m>=7 and m-1>=6 and m-1-rankAfter>=2 and rankAfter==4
    uniquely=unique and k==candidate and not corrAmb and not r['highLeverage'];candidateEligible=uniquely and geometryEligible
    r.update(globalReviewFlag=glob,nominalGlobalFlag=nom,uniqueReviewIdentification=uniquely,identificationAmbiguous=bool(glob and r['localReviewFlag'] and not uniquely),geometryExclusionSafeguards=geometryEligible,reviewExclusionEligible=candidateEligible,statisticalExclusionEligible=False,retained=True)
    reasons=[]
    if r['localReviewFlag'] or glob or r['nominalLocalFlag']:
     if not glob:reasons.append('no empirical global review flag')
     if len(loc)!=1:reasons.append('zero or multiple local review candidates')
     if corrAmb:reasons.append('highly correlated alternative residual signatures')
     if r['highLeverage']:reasons.append('residual cofactor below 0.1')
     if not geometryEligible:reasons.append('redundancy/rank exclusion guard')
     reasons.append('statistical model not validated for exclusion; flag-only retained')
     dx=np.linalg.lstsq(A[keep]*np.sqrt(w[keep,None]),e[keep]*np.sqrt(w[keep]),rcond=None)[0];post=e[keep]-A[keep]@dx
     ledger.append(dict(epochIndex=ix,day=day,epoch=r['epoch'],satellite=r['satellite'],observationID=r['observationID'],globalReviewFlag=glob,localReviewFlag=r['localReviewFlag'],nominalGlobalFlag=nom,nominalLocalFlag=r['nominalLocalFlag'],z=r['z'],residualCofactor=r['residualCofactor'],uniqueReviewIdentification=uniquely,reviewExclusionEligible=candidateEligible,statisticalExclusionEligible=False,exclusionApplied=False,observationsBefore=m,candidateObservationsAfter=m-1,actualMaskObservationsAfter=m,rankAfterHypotheticalOmission=rankAfter,linearisedOmissionXYZShift_m=float(np.linalg.norm(dx[:3])),linearisedOmissionClockRangeShift_m=float(dx[3]),linearisedRemainingRawRMS_m=float(np.sqrt(np.mean(post**2))),reason='; '.join(reasons)))
    masks.append(dict(epochIndex=ix,day=day,epoch=r['epoch'],observationID=r['observationID'],satellite=r['satellite'],keep=True,active=False,reviewExclusionEligible=candidateEligible,statisticalExclusionEligible=False,decision='retain_flag_only' if r['localReviewFlag'] or glob else 'retain',frozenRulesSHA256=sha(P/'EVALUATION_RULES_FROZEN.json')))
   alleps.append(ep)
  allobs+=obs
 out('OBSERVATION_QC_LEDGER.csv',allobs);out('EPOCH_QC_LEDGER.csv',alleps);out('CANDIDATE_OBSERVATION_MASKS.csv',masks);out('EXCLUSION_REVIEW_LEDGER.csv',ledger);out('DAY_RESIDUAL_STATISTICS.csv',days);out('ELEVATION_DIAGNOSTICS.csv',elevs);out('SATELLITE_TEMPORAL_CORRELATIONS.csv',acs)
 # Conditional local detection power is a design illustration, not calibrated
 # field detection/identification performance or an injected-data experiment.
 for lo,hi in [(0,.1),(.1,.25),(.25,.5),(.5,1.00001)]:
  group=[r for r in allobs if lo<=r['residualCofactor']<hi];v=np.array([np.sqrt(r['weight']*r['residualCofactor'])/sc for r in group]);k=model['nominalLocalZThreshold']
  for delta in [3,10,30,100]:
   pp=stats.norm.sf(k-delta*v)+stats.norm.cdf(-k-delta*v)
   power.append(dict(residualCofactorLower=lo,residualCofactorUpper=min(1,hi),observations=len(group),assumedIFBias_m=delta,conditionalMedianLocalPower=float(np.median(pp)),conditionalMinLocalPower=float(np.min(pp)),conditionalMaxLocalPower=float(np.max(pp)),assumption='independent Gaussian observations and working calibrated scale; unvalidated model illustration; not correct-identification probability'))
 out('CONDITIONAL_DETECTION_POWER.csv',power)
 out('FLAG_COUNTS_BY_SATELLITE.csv',[dict(day=d,satellite=sat,observations=len(g),localReviewFlags=sum(r['localReviewFlag'] for r in g),nominalLocalFlags=sum(r['nominalLocalFlag'] for r in g),uniqueReviewIdentifications=sum(r['uniqueReviewIdentification'] for r in g),reviewExclusionEligible=sum(r['reviewExclusionEligible'] for r in g),actualExclusions=0) for d in [1,2,3] for sat in sorted({r['satellite'] for r in allobs if int(r['day'])==d}) if (g:=[r for r in allobs if int(r['day'])==d and r['satellite']==sat])])
 summaries=[]
 for d in [1,2,3]:
  ep=[r for r in alleps if int(r['day'])==d];ob=[r for r in allobs if int(r['day'])==d];summaries.append(dict(day=d,epochs=len(ep),observations=len(ob),globalReviewEpochs=sum(r['globalReviewFlag'] for r in ep),localReviewEpochs=sum(int(r['localReviewFlags'])>0 for r in ep),globalAndLocalReviewEpochs=sum(r['globalReviewFlag'] and int(r['localReviewFlags'])>0 for r in ep),nominalGlobalEpochs=sum(r['nominalGlobalFlag'] for r in ep),nominalLocalEpochs=sum(int(r['nominalLocalFlags'])>0 for r in ep),uniqueReviewIdentificationEpochs=sum(r['uniqueReviewIdentification'] for r in ob),reviewExclusionEligibleEpochs=sum(r['reviewExclusionEligible'] for r in ob),actualExclusions=0,observationsAfterCandidateMask=len(ob)))
 out('DAILY_FLAG_AND_AVAILABILITY_COUNTS.csv',summaries)
 anomalies=[r for r in allobs if int(r['day'])==3 and ((r['epoch'].endswith('11:19:30') and r['satellite']=='G23') or (r['epoch'].endswith('20:19:30') and r['satellite']=='G20'))];assert len(anomalies)==2;out('ANOMALY_QC_DETAILS.csv',anomalies)
 assert len(alleps)==8640 and len(allobs)==76338 and len(masks)==76338 and all(r['keep'] and not r['active'] for r in masks)
 dump('QC_FINAL_STATUS.json',dict(status='phase2c_completed_flag_only',epochs=8640,observations=76338,allCandidateMasksInactive=True,actualExclusions=0,validationCentralGatesPassed=fr['centralGatesPassed'],failedGates=fr['failedGates'],knownAnomaliesUsedForTuning=False,evaluationBlinded=False,MATLABExecuted=False,screenedSolverAttempts=0,dayCounts=summaries))
 print(json.dumps(json.loads((P/'QC_FINAL_STATUS.json').read_text()),indent=2))
if __name__=='__main__':{'calibrate':calibrate,'validate':validate,'evaluate':evaluate}[sys.argv[1]]()
