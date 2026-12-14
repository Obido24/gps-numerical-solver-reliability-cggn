function [delay_m,details] = gpt2w_slant_delay(record,receiverEcef_m,gridFile,minElevation_deg)
%GPT2W_SLANT_DELAY GPT2w blind-model slant delay for one GPS observation.
% record.Time is a timezone-naive MATLAB datetime carrying GPS time.
% receiverEcef_m is the antenna reference point in ECEF metres and
% record.satpos_tx_m is the transmit-time satellite ECEF position in metres.
% Feb-2016 GPS->UTC conversion uses GPS-UTC = 17 s. GPT2w is seasonal, so UTC
% is used for its MJD input. GPT2w provides pressure/met parameters and VMF1
% coefficients; Saastamoinen gives ZHD and the Askne-Nordius relation gives
% blind-model ZWD. The VMF1 mapping functions map both zenith delays to LOS.
if nargin<4||isempty(minElevation_deg), minElevation_deg=5; end
if ~isfield(record,'Time')||~isfield(record,'satpos_tx_m')
    error('TROPO:Record','Expected record.Time and record.satpos_tx_m.');
end
if numel(receiverEcef_m)~=3||any(~isfinite(receiverEcef_m))||any(~isfinite(record.satpos_tx_m))
    error('TROPO:Coordinates','Finite ECEF coordinates in metres are required.');
end
if exist(gridFile,'file')~=2,error('TROPO:Grid','GPT2w grid not found: %s',gridFile);end
sat=record.satpos_tx_m(:); rx=receiverEcef_m(:); [lat,lon,hEll]=ecef_to_geodetic(rx);
if record.Time<datetime(2016,2,1)||record.Time>=datetime(2016,2,4)
    error('TROPO:TimeRange','This wrapper fixes GPS-UTC=17 s for the CGGN February 2016 interval only.');
end
los=(sat-rx);los=los/norm(los); east=[-sin(lon);cos(lon);0];
north=[-sin(lat)*cos(lon);-sin(lat)*sin(lon);cos(lat)];up=[cos(lat)*cos(lon);cos(lat)*sin(lon);sin(lat)];
elevation=asin(max(-1,min(1,dot(los,up))));
if elevation<minElevation_deg*pi/180
    delay_m=NaN; details=struct('status','rejected_low_elevation', ...
        'elevation_deg',elevation*180/pi,'minimumElevation_deg',minElevation_deg, ...
        'reason','GPT2w/VMF1 mapping is not evaluated below the configured cutoff');
    return
end
% RINEX epoch is GPS time. GPS-UTC was 17 s throughout February 2016.
utc=record.Time-seconds(17); dmjd=datenum(utc)-datenum(1858,11,17);
troproot=fileparts(gridFile); old=pwd; cleanup=onCleanup(@()cd(old)); cd(troproot); %#ok<NASGU>
[p_hPa,~,~,Tm_K,e_hPa,ah,aw,lambda,undu_m]=gpt2_5w(dmjd,lat,lon,hEll,1,0);
zhd_m=saasthyd(p_hPa,lat,hEll);
% Askne & Nordius (1987), with e in hPa, Tm in K and lambda dimensionless.
Rv=461.5; k2prime=22.1; k3=373900; g=9.80665;
zwd_m=1e-6*(k2prime+k3/Tm_K)*Rv/(g*(lambda+1))*e_hPa;
zd=pi/2-elevation; [mh,mw]=vmf1_ht(ah,aw,dmjd,lat,hEll,zd);
delay_m=mh*zhd_m+mw*zwd_m;
details=struct('utcTime',utc,'gpsUtcOffset_s',17,'modifiedJulianDateUtc',dmjd, ...
 'latitude_rad',lat,'longitude_rad',lon,'ellipsoidalHeight_m',hEll, ...
 'heightInputDefinition','WGS84 ellipsoidal height in metres; GPT2w internally converts with its geoid undulation to orthometric height and reduces from grid height', ...
 'gpt2wGeoidUndulation_m',undu_m,'pressure_hPa',p_hPa,'temperatureMean_K',Tm_K, ...
 'vapourPressure_hPa',e_hPa,'waterVapourDecreaseFactor',lambda, ...
 'hydrostaticZenithDelay_m',zhd_m,'wetZenithDelay_m',zwd_m, ...
 'hydrostaticMapping',mh,'wetMapping',mw,'elevation_deg',elevation*180/pi, ...
 'slantDelay_m',delay_m,'model','GPT2w + Saastamoinen ZHD + Askne-Nordius ZWD + VMF1 height mapping');
end

function [lat,lon,h]=ecef_to_geodetic(x)
a=6378137.0; f=1/298.257223563; e2=f*(2-f); lon=atan2(x(2),x(1));
p=hypot(x(1),x(2)); lat=atan2(x(3),p*(1-e2));
for k=1:10
    N=a/sqrt(1-e2*sin(lat)^2); h=p/cos(lat)-N;
    latNew=atan2(x(3),p*(1-e2*N/(N+h)));
    if abs(latNew-lat)<1e-14,lat=latNew;break;end
    lat=latNew;
end
N=a/sqrt(1-e2*sin(lat)^2);h=p/cos(lat)-N;
end
