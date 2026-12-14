function [B,geo]=jgst_geodetic_enu(x)
% WGS84 ECEF -> geodetic ENU rotation; all Cartesian inputs in metres.
x=x(:);a=6378137;f=1/298.257223563;e2=f*(2-f);
if numel(x)~=3||any(~isfinite(x))||norm(x)<1
 error('JGST:InvalidReference','Finite noncentral ECEF reference required.');
end
p=hypot(x(1),x(2));lon=atan2(x(2),x(1));
if p<1e-9
 lat=sign(x(3))*pi/2;h=abs(x(3))-a*(1-f);iterations=0;
else
 lat=atan2(x(3),p*(1-e2));
 for iterations=1:30
  N=a/sqrt(1-e2*sin(lat)^2);
  next=atan2(x(3)+e2*N*sin(lat),p);
  change=abs(next-lat);lat=next;
  if change<1e-15,break,end
 end
 if change>=1e-13,error('JGST:GeodeticIteration','Geodetic conversion did not converge.');end
 N=a/sqrt(1-e2*sin(lat)^2);
 if abs(cos(lat))>abs(sin(lat)),h=p/cos(lat)-N;
 else,h=x(3)/sin(lat)-N*(1-e2);end
end
B=[-sin(lon),cos(lon),0; ...
 -sin(lat)*cos(lon),-sin(lat)*sin(lon),cos(lat); ...
 cos(lat)*cos(lon),cos(lat)*sin(lon),sin(lat)];
geo=struct('latitude_rad',lat,'longitude_rad',lon,'height_m',h, ...
 'ellipsoid','WGS84','semiMajorAxis_m',a,'inverseFlattening',1/f,'iterations',iterations);
end
