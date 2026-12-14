"""Deterministic real-direction visibility scan; freezes selection before solves."""
from pathlib import Path
import pickle,csv,json,hashlib,time
import numpy as np
P=Path(__file__).resolve().parent;C=P.parent/'jgst_phase2c_20261211'
def dump(n,x):(P/n).write_text(json.dumps(x,indent=2)+'\n')
def write(n,rr):
 with (P/n).open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rr[0]));w.writeheader();w.writerows(rr)
def main():
 start=time.perf_counter();scenarios=[dict(name='unrestricted',family='base')]
 scenarios += [dict(name=f'elevation_{el}',family='elevation',cutoff=el) for el in [15,20,25,30,40]]
 scenarios += [dict(name=f'sector_{width}_{centre}',family='azimuth_sector',width=width,centre=centre) for width in [60,90,120,180] for centre in range(0,360,45)]
 scenarios += [dict(name=f'canyon_{street}_{ratio}',family='urban_canyon',street=street,H_over_W=ratio) for street in range(0,180,30) for ratio in [.25,.5,1,2]]
 dump('PHASE3_SCENARIOS_FROZEN.json',dict(scenarios=scenarios,epochCount=8640,scenariosPerEpoch=len(scenarios),definition='Canyon: infinitely long parallel walls, receiver at street centre; horizon elevation atan(2 H/W abs(sin(azimuth-street))). Baseline accepted membership retained; no LOS changes.',selection='Before solver runs: each day/family median full-rank condition representative, top5 full-rank condition, one lowest nonzero-rank case and one empty case; global top20; deduplicate actual epoch/mask; selection independent of solver outcomes.',severeLabel='conditionScaled >= 1e6 is a descriptive stratum only, not a universal reliability threshold',kind='frozen terminal linearised systems; actual saved residual vector subset'))
 rows=[];data={};selected={}
 def take(row,reason):
  key=(row['epochIndex'],row['maskBits']);selected.setdefault(key,dict(row,selectionReasons=[]))['selectionReasons'].append(reason)
 for day in [1,2,3]:
  source=C/f'RAW_DAY{day}.pkl';systems=pickle.load(source.open('rb'));dayrows=[]
  for j,(A,b,w,M,ids,sats,el,az) in enumerate(systems):
   ix=(day-1)*2880+j+1;data[ix]=(A,b,w,ids,sats,el,az)
   for sc in scenarios:
    if sc['family']=='base':keep=np.ones(len(w),bool)
    elif sc['family']=='elevation':keep=el>=sc['cutoff']
    elif sc['family']=='azimuth_sector':keep=abs((az-sc['centre']+180)%360-180)>sc['width']/2
    else:
     horizon=np.degrees(np.arctan(2*sc['H_over_W']*abs(np.sin(np.radians(az-sc['street'])))));keep=el>=horizon
    n=int(sum(keep));rank=0;cond=float('inf');mn=0.;physical=float('inf')
    if n:
     aa=A[keep]*np.sqrt(w[keep,None]);scales=np.sqrt(np.sum(aa*aa,axis=0));ss=np.linalg.svd(aa/scales,compute_uv=False);rank=int(sum(ss>max(aa.shape)*np.spacing(ss[0])));mn=float(ss[-1]);
     if rank==4:cond=float(ss[0]/ss[-1]);physical=float(np.linalg.cond(A[keep]))
    bits=''.join('1' if k else '0' for k in keep);row=dict(epochIndex=ix,day=day,scenario=sc['name'],family=sc['family'],maskBits=bits,observations=n,rank=rank,conditionScaled=cond,conditionPhysical=physical,minSingularValue=mn,classification='insufficient_observations' if n<4 else 'rank_deficient' if rank<4 else 'full_rank',residualDf=n-rank);rows.append(row);dayrows.append(row)
  for family in ['base','elevation','azimuth_sector','urban_canyon']:
   rr=[r for r in dayrows if r['family']==family];full=[r for r in rr if r['rank']==4];good=[r for r in full if r['observations']>=6]
   if good:
    med=np.median([r['conditionScaled'] for r in good]);take(min(good,key=lambda r:(abs(r['conditionScaled']-med),r['epochIndex'],r['scenario'])),'day_family_median')
   for r in sorted(full,key=lambda r:(-r['conditionScaled'],r['epochIndex'],r['scenario']))[:5]:take(r,'day_family_top5_condition')
   poor=[r for r in rr if 0<r['rank']<4]
   if poor:take(min(poor,key=lambda r:(r['rank'],r['epochIndex'],r['scenario'])),'day_family_insufficient_nonzero_rank')
   empty=[r for r in rr if r['observations']==0]
   if empty:take(min(empty,key=lambda r:(r['epochIndex'],r['scenario'])),'day_family_no_visibility')
  print('Visibility scanned day',day,'configurations',len(dayrows),flush=True)
 for r in sorted([r for r in rows if r['rank']==4],key=lambda r:(-r['conditionScaled'],r['epochIndex'],r['scenario']))[:20]:take(r,'global_top20_condition')
 selectedRows=sorted(selected.values(),key=lambda r:(r['epochIndex'],r['maskBits']))
 for i,r in enumerate(selectedRows):r['caseID']=f'P3_{i+1:03d}';r['selectionReasons']=';'.join(sorted(set(r['selectionReasons'])))
 fixtures={r['caseID']:dict(row=r,A=data[r['epochIndex']][0][np.array(list(r['maskBits']))=='1'],b=data[r['epochIndex']][1][np.array(list(r['maskBits']))=='1'],w=data[r['epochIndex']][2][np.array(list(r['maskBits']))=='1']) for r in selectedRows}
 write('PHASE3_FULL_VISIBILITY_SCAN.csv',rows);write('PHASE3_FROZEN_SELECTION.csv',selectedRows)
 with (P/'PHASE3_SELECTED_SYSTEMS.pkl').open('wb') as f:pickle.dump(fixtures,f)
 counts={}
 for family in ['base','elevation','azimuth_sector','urban_canyon']:
  rr=[r for r in rows if r['family']==family];ff=[r for r in rr if r['rank']==4];counts[family]=dict(configurations=len(rr),fullRank=len(ff),insufficient=sum(r['observations']<4 for r in rr),rankDeficientWithAtLeastFour=sum(r['observations']>=4 and r['rank']<4 for r in rr),maximumScaledCondition=max(r['conditionScaled'] for r in ff),severeAbove1e6=sum(r['conditionScaled']>=1e6 for r in ff))
 dump('PHASE3_SCAN_STATUS.json',dict(status='visibility_scan_and_selection_frozen',configurations=len(rows),selectedSystems=len(fixtures),families=counts,elapsed_s=time.perf_counter()-start,solverOutcomesUsedForSelection=False,inputHashes={f'RAW_DAY{d}.pkl':hashlib.sha256((C/f'RAW_DAY{d}.pkl').read_bytes()).hexdigest() for d in [1,2,3]}));print(counts,flush=True)
if __name__=='__main__':main()
