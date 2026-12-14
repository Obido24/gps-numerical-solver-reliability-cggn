function met=cggn_met_context(day,receiverEcef_m,gridFile)
% Hourly GPT2w coefficients for diagnostic processing; linear in between.
% The hourly approximation and fixed RINEX initial ARP are model limitations.
if exist(gridFile,'file')~=2,error('CGGN:GPT2wGrid','Missing %s',gridFile);end
x=receiverEcef_m(:);a=6378137;f=1/298.257223563;e2=f*(2-f);
lon=atan2(x(2),x(1));p=hypot(x(1),x(2));lat=atan2(x(3),p*(1-e2));
for k=1:10
 N=a/sqrt(1-e2*sin(lat)^2);h=p/cos(lat)-N;
 next=atan2(x(3),p*(1-e2*N/(N+h)));
 if abs(next-lat)<1e-14,lat=next;break,end
 lat=next;
end
N=a/sqrt(1-e2*sin(lat)^2);h=p/cos(lat)-N;
met.latitude_rad=lat;met.longitude_rad=lon;met.height_m=h;
met.up=[cos(lat)*cos(lon);cos(lat)*sin(lon);sin(lat)];
met.times=day+hours(0:24);met.values=zeros(25,4);
old=pwd;cleanup=onCleanup(@()cd(old));cd(fileparts(gridFile)); %#ok<NASGU>
for k=1:25
 utc=met.times(k)-seconds(17);
 dmjd=datenum(utc)-datenum(1858,11,17);
 [pressure,~,~,Tm,vapor,ah,aw,lambda]=gpt2_5w(dmjd,lat,lon,h,1,0);
 zhd=saasthyd(pressure,lat,h);
 zwd=1e-6*(22.1+373900/Tm)*461.5/(9.80665*(lambda+1))*vapor;
 met.values(k,:)=[zhd zwd ah aw];
end
met.model='GPT2w hourly linear coefficient interpolation; Saastamoinen ZHD; Askne-Nordius ZWD; VMF1; GPS-UTC 17 s';
met.coordinatePoint='RINEX approximate ECEF treated as receiver antenna point for diagnostic model only';
end
