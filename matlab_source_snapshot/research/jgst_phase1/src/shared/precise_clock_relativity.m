function [effectiveClock_s,periodicCorrection_s]=precise_clock_relativity(rawClock_s,position_ecef_m,velocity_ecef_mps)
% User-side periodic GPS relativity term for an IGS precise satellite clock.
% Matches RTKLIB 2.4.3 b34 peph2pos(): dts=dtss-2*r dot v/c^2.
c=299792458;
if ~isscalar(rawClock_s)||~isfinite(rawClock_s)||numel(position_ecef_m)~=3|| ...
        numel(velocity_ecef_mps)~=3||any(~isfinite(position_ecef_m(:)))|| ...
        any(~isfinite(velocity_ecef_mps(:)))
 error('CLOCKREL:Input','Clock must be finite and state vectors must have three finite components.');
end
periodicCorrection_s=-2*dot(position_ecef_m(:),velocity_ecef_mps(:))/(c*c);
effectiveClock_s=rawClock_s+periodicCorrection_s;
end
