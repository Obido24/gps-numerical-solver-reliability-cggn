function [position_m,velocity_mps,reason]=interpolate_sp3_position_velocity(orbit,id,t)
% Interpolate SP3 ECEF position and its derivative at datetime t.
% Uses the same local eight-node barycentric polynomial as the existing
% processor; velocity is the analytic derivative of that polynomial.
position_m=nan(3,1);velocity_mps=nan(3,1);reason='missing_orbit';
j=find(strcmp(orbit.satlist,id),1);if isempty(j),return,end
sec=seconds(orbit.epochs-orbit.epochs(1));target=seconds(t-orbit.epochs(1));
if target<sec(1)||target>sec(end),reason='coverage';return,end
[~,m]=min(abs(sec-target));first=max(1,min(numel(sec)-7,m-3));ix=first:first+7;
if numel(ix)~=8||any(~orbit.validPosition(ix,j)),return,end
tt=sec(ix);dt=diff(tt);
if any(abs(dt-dt(1))>0.01)||dt(1)<=0,reason='orbit_gap';return,end
xyz=squeeze(orbit.position_m(ix,j,:));
if size(xyz,1)~=8||size(xyz,2)~=3,reason='missing_orbit';return,end
u=(target-tt(1))/dt(1);nodes=(0:7)';delta=u-nodes;
% Barycentric weights for equally spaced nodes 0,...,7.
bw=[1;-7;21;-35;35;-21;7;-1];
exact=find(abs(delta)<1e-12,1);
if ~isempty(exact)
 position_m=xyz(exact,:)';
 velocity_mps=zeros(3,1);
 for k=1:8
  if k==exact,continue,end
  velocity_mps=velocity_mps+ ...
   (bw(k)/bw(exact))*(xyz(k,:)'-xyz(exact,:)')/((nodes(exact)-nodes(k))*dt(1));
 end
else
 alpha=bw./delta;den=sum(alpha);position_m=(alpha'*xyz/den)';
 alphaPrime=-bw./(delta.^2*dt(1));
 velocity_mps=((alphaPrime'*(xyz-position_m'))/den)';
end
if all(isfinite(position_m))&&all(isfinite(velocity_mps)),reason='';end
end
