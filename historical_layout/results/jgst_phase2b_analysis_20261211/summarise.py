from pathlib import Path
import sys,csv,json,math,shutil
from collections import Counter
import numpy as np
ROOT=Path(__file__).resolve().parents[2];P=Path(__file__).resolve().parent;sys.path.insert(0,str(ROOT/'research/jgst_phase1/python'))
from analyse_phase1d import stats,enu,clean
def read(n):return list(csv.DictReader((P/n).open(encoding='utf-8-sig',newline='')))
def csvout(n,rr):
 keys=list(dict.fromkeys(k for r in rr for k in r))
 with (P/n).open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rr)
def f(r,k):
 try:return float(r[k])
 except (ValueError,KeyError,TypeError):return np.nan
def b(r,k):return str(r.get(k,'')) in ['True','1','1.0']
M=['QR','SVD','PCG','LSQR','Gauss-Seidel']
def main():
 a=read('FULL_ATTEMPT_RESULTS.csv');lin=read('FULL_LINEAR_DIAGNOSTICS.csv');geo=read('FULL_GEOMETRY.csv');hp=read('HIGH_PRECISION_VERIFICATION.csv');validation=json.loads((P/'VALIDATION.json').read_text());hps=json.loads((P/'HP_STATUS.json').read_text())
 perf=[];failure=[];daily=[]
 for day in [0,1,2,3]:
  for m in M:
   rr=[r for r in a if r['method']==m and (day==0 or f(r,'day')==day)];n=len(rr);row=dict(day='pooled' if not day else day,method=m,attempts=n,converged=sum(b(r,'converged') for r in rr),nativeLastSuccess=sum(b(r,'nativeConverged') for r in rr),commonLastAccepted=sum(b(r,'commonAccepted') for r in rr));row['convergedPercent']=row['converged']/n*100;row['failed']=n-row['converged'];perf.append(row)
   for label,count in Counter(r['failure'] or 'converged' for r in rr).items():failure.append(dict(day=row['day'],method=m,classification=label,count=count,denominator=n,percent=count/n*100))
 csvout('METHOD_CONVERGENCE.csv',perf);csvout('FAILURE_CLASSIFICATIONS.csv',failure)
 lookup={(int(float(r['epochIndex'])),r['method']):r for r in a};qr=[r for r in a if r['method']=='QR' and b(r,'converged')];centre=np.array([[f(r,k) for k in ['X_m','Y_m','Z_m']] for r in qr]).mean(axis=0);B=enu(centre)
 paired=[];agreement=[];scatter=[];coordinate=[]
 for r in a:
  q=lookup[(int(float(r['epochIndex'])),'QR')];both=b(r,'converged') and b(q,'converged');dx=np.array([f(r,k)-f(q,k) for k in ['X_m','Y_m','Z_m']]);de=B@dx;db=f(r,'clockRange_m')-f(q,'clockRange_m')
  paired.append(dict(epochIndex=int(float(r['epochIndex'])),epoch=r['epoch'],day=int(float(r['day'])),method=r['method'],mutuallyConverged=both,XYZDifference_m=float(np.linalg.norm(dx)) if both else np.nan,eastDifference_m=de[0] if both else np.nan,northDifference_m=de[1] if both else np.nan,upDifference_m=de[2] if both else np.nan,clockRangeDifference_m=db if both else np.nan,clockDifference_ns=db/299792458*1e9 if both else np.nan))
 for day in [0,1,2,3]:
  for m in M:
   rr=[r for r in paired if r['method']==m and (not day or r['day']==day)];valid=[r for r in rr if r['mutuallyConverged']]
   for metric in ['XYZDifference_m','eastDifference_m','northDifference_m','upDifference_m','clockRangeDifference_m','clockDifference_ns']:agreement.append(dict(day='pooled' if not day else day,method=m,metric=metric,eligiblePairs=len(rr),excludedPairs=len(rr)-len(valid),**stats([r[metric] for r in valid])))
   rr=[r for r in a if r['method']==m and b(r,'converged') and (not day or f(r,'day')==day)]
   xyz=np.array([[f(r,k) for k in ['X_m','Y_m','Z_m']] for r in rr]);xyzmean=xyz.mean(axis=0);local=(B@(xyz-xyzmean).T).T
   for j,label in enumerate(['east','north','up']):scatter.append(dict(day='pooled' if not day else day,method=m,metric=label+'_centred_m',**stats(local[:,j])))
   for metric in ['X_m','Y_m','Z_m','clockRange_m','clock_s','rawRMS_m','weightedRMS_m','upClockCorrelation','outerIterations','innerIterations','PDOP','GDOP']:
    scatter.append(dict(day='pooled' if not day else day,method=m,metric=metric,**stats([f(r,metric) for r in rr])))
   if m=='QR' and day:
    for r,loc in zip(rr,local):coordinate.append(dict(epoch=r['epoch'],day=day,eastCentred_m=loc[0],northCentred_m=loc[1],upCentred_m=loc[2],clockRange_m=f(r,'clockRange_m'),rawRMS_m=f(r,'rawRMS_m')))
 covariance=read('CONDITIONAL_COVARIANCE.csv')
 for day in [0,1,2,3]:
  rr=[r for r in covariance if not day or f(r,'day')==day]
  for metric in ['formalEastSD_m','formalNorthSD_m','formalUpSD_m','formalClockRangeSD_m','upClockCovariance_m2','varianceFactor']:
   scatter.append(dict(day='pooled' if not day else day,method='QR',metric=metric,**stats([f(r,metric) for r in rr])))
 csvout('POSITION_CLOCK_PAIRS.csv',paired);csvout('AGREEMENT_STATISTICS.csv',agreement);csvout('DAILY_SCATTER_RESIDUAL_STATS.csv',scatter);csvout('QR_CENTRED_COORDINATES.csv',coordinate)
 visibility=[];geostats=[]
 for day in [0,1,2,3]:
  rr=[r for r in geo if not day or f(r,'day')==day]
  for n,c in sorted(Counter(int(f(r,'observations')) for r in rr).items()):visibility.append(dict(day='pooled' if not day else day,acceptedSatellites=n,epochs=c,denominator=len(rr),percent=c/len(rr)*100))
  for metric in ['conditionPhysical','conditionWeighted','conditionScaled','conditionNormal','minSingularPhysical','minSingularScaled','rank','minimumElevation_deg']:geostats.append(dict(day='pooled' if not day else day,metric=metric,**stats([f(r,metric) for r in rr])))
 csvout('VISIBILITY_DISTRIBUTION.csv',visibility);csvout('GEOMETRY_STATISTICS.csv',geostats)
 csvout('SIX_SATELLITE_EPOCHS.csv',[r for r in geo if f(r,'observations')==6])
 csvout('WEAKEST_NATURAL_GEOMETRY.csv',sorted(geo,key=lambda r:-f(r,'conditionScaled'))[:30])
 visibilityPerf=[]
 for day in [0,1,2,3]:
  for n in sorted({int(f(r,'observations')) for r in a}):
   for m in M:
    rr=[r for r in a if r['method']==m and int(f(r,'observations'))==n and (not day or f(r,'day')==day)]
    if rr:visibilityPerf.append(dict(day='pooled' if not day else day,acceptedSatellites=n,method=m,attempts=len(rr),converged=sum(b(r,'converged') for r in rr),failed=sum(not b(r,'converged') for r in rr)))
 csvout('SATELLITE_COUNT_PERFORMANCE.csv',visibilityPerf)
 iteration=[];flags=[];gs=[]
 for day in [0,1,2,3]:
  for m in M:
   rr=[r for r in lin if r['method']==m and (not day or f(r,'day')==day)];iteration.append(dict(day='pooled' if not day else day,method=m,linearSolves=len(rr),nativeSuccess=sum(b(r,'nativeConverged') for r in rr),commonAccepted=sum(b(r,'commonAccepted') for r in rr),nativeCommonDisagreements=sum(b(r,'nativeConverged')!=b(r,'commonAccepted') for r in rr),iterationCap=sum(f(r,'iterations')>=500 for r in rr),overFour=sum(f(r,'iterations')>4 for r in rr),exactlyThree=sum(f(r,'iterations')==3 for r in rr),**{'iterations_'+k:v for k,v in stats([f(r,'iterations') for r in rr]).items()}))
   for key,count in Counter((r['nativeFlag'],r['nativeTermination'],r['failure']) for r in rr).items():flags.append(dict(day='pooled' if not day else day,method=m,nativeFlag=key[0],nativeTermination=key[1],failure=key[2],count=count,denominator=len(rr)))
 for r in lin:
  if r['method']=='Gauss-Seidel' and f(r,'iterations')>=500:gs.append(r)
 csvout('ITERATION_STATISTICS.csv',iteration);csvout('NATIVE_FLAGS.csv',flags);csvout('GS_CAPPED_INCREMENTS.csv',gs)
 hpc=[]
 for policy in ['commonClassification','jointClassification']:
  for m in M:
   rr=[r for r in hp if r['method']==m]
   for label,count in Counter(r[policy] for r in rr).items():hpc.append(dict(policy=policy,method=m,classification=label,count=count,verifiedDenominator=len(rr)))
 csvout('HP_CLASSIFICATION_COUNTS.csv',hpc)
 # Keep observed anomaly position/clock conclusions paired with numerical verification scope.
 anomalypositions=[r for r in a if int(float(r['epochIndex'])) in [7120,8200]];csvout('ANOMALY_POSITION_CLOCK.csv',anomalypositions)
 summary=dict(validation=validation,highPrecision=hps,overall=[r for r in perf if r['day']=='pooled'],iteration=[r for r in iteration if r['day']=='pooled'],QRInternalReferenceECEF_m=centre.tolist(),ENUDefinition='WGS84 geodetic rotation at pooled QR mean; daily scatter centred on each method/day mean; no external truth',currentFreeBytes=shutil.disk_usage(ROOT).free,observedOnly=True,externalAccuracyAssessed=False)
 (P/'PRINCIPAL_FINDINGS.json').write_text(json.dumps(clean(summary),indent=2)+'\n');print(json.dumps(clean(summary),indent=2))
 # Small typed table blocks for artifact-tool workbook, never raw43k data duplicated in XLSX.
 tables=[]
 def table(name,title,source,cols,records):tables.append(dict(name=name,title=title,source=source,headers=[a for a,b in cols],rows=[[clean(r.get(b)) for a,b in cols] for r in records]))
 table('Convergence','Full unscreened convergence: 1–3 February 2016','METHOD_CONVERGENCE.csv',[('Method','method'),('Attempts','attempts'),('Converged','converged'),('Failed','failed'),('Native last success','nativeLastSuccess'),('Common last accepted','commonLastAccepted')],[r for r in perf if r['day']=='pooled'])
 table('Daily','Daily convergence','METHOD_CONVERGENCE.csv',[('Day','day'),('Method','method'),('Attempts','attempts'),('Converged','converged'),('Failed','failed')],[r for r in perf if r['day']!='pooled'])
 table('Visibility','Accepted satellites: complete epoch census','VISIBILITY_DISTRIBUTION.csv',[('Day','day'),('Satellites','acceptedSatellites'),('Epochs','epochs'),('Denominator','denominator'),('Percent','percent')],visibility)
 statcols=[('Metric','metric'),('n','n'),('Median','median'),('Mean','mean'),('SD','SD'),('p95','p95'),('Maximum','max')]
 table('Geometry','Initial accepted geometry: binary64 diagnostics','GEOMETRY_STATISTICS.csv',statcols,[r for r in geostats if r['day']=='pooled'])
 table('Agreement','Matched converged solutions relative to QR','AGREEMENT_STATISTICS.csv',[('Method','method'),('Metric','metric'),('Matched n','n'),('Excluded','excludedPairs'),('Median','median'),('RMS','RMS'),('Maximum absolute','maxAbs')],[r for r in agreement if r['day']=='pooled' and r['method']!='QR' and r['metric'] in ['XYZDifference_m','clockRangeDifference_m','clockDifference_ns']])
 table('Scatter','QR daily scatter, residuals and conditional correlation','DAILY_SCATTER_RESIDUAL_STATS.csv',[('Day','day')]+statcols,[r for r in scatter if r['day']!='pooled' and r['method']=='QR' and r['metric'] in ['east_centred_m','north_centred_m','up_centred_m','rawRMS_m','clockRange_m','upClockCorrelation']])
 table('Covariance','Conditional formal uncertainty: relative weights, assumed sigma = 1','CONDITIONAL_COVARIANCE.csv',[('Day','day')]+statcols,[r for r in scatter if r['day']!='pooled' and r['method']=='QR' and r['metric'] in ['formalEastSD_m','formalNorthSD_m','formalUpSD_m','formalClockRangeSD_m','upClockCovariance_m2']])
 table('Iterations','All stored linear solves: counts and iterations','ITERATION_STATISTICS.csv',[('Method','method'),('Linear solves','linearSolves'),('Median iterations','iterations_median'),('p95 iterations','iterations_p95'),('Cap events','iterationCap'),('Native/common disagreement','nativeCommonDisagreements'),('Exactly three','exactlyThree')],[r for r in iteration if r['day']=='pooled'])
 table('HP','Independent verification of selected same-system increments','HP_CLASSIFICATION_COUNTS.csv',[('Policy','policy'),('Method','method'),('Classification','classification'),('Count','count'),('Verified denominator','verifiedDenominator')],hpc)
 obs=read('ANOMALY_OBSERVATIONS.csv');table('Anomalies','Unscreened QR post-fit observation evidence','ANOMALY_OBSERVATIONS.csv',[('Epoch GPS','epoch'),('Satellite','satellite'),('P2−P1 m','P2minusP1_m'),('Elevation deg','elevation_deg'),('Relative weight','weight'),('Post-fit residual m','postfitResidual_m'),('Epoch RMS m','QRResidualRMS_m')],[{k:(float(v) if k not in ['epoch','satellite'] else v) for k,v in r.items()} for r in obs])
 (P/'WORKBOOK_TABLES.json').write_text(json.dumps(tables,indent=2)+'\n')
if __name__=='__main__':main()
