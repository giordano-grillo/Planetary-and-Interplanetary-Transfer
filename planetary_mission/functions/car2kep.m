function [a,e,i,OM,om,th] = car2kep (rr,vv,mu)
%--------------------------------------------------------------------------
% car2kep: FROM CARTESIAN COORDINATES TO KEPLERIAN ELEMENTS
%
%   Prototype:
%       [a,e,i,OM,om,th] = car2kep (rr,vv,mu)
%
%   Input:
%       rr = position vector [km]
%       vv = velocity vector [km/s]
%       mu = planetary constant (mu = mass * G) [km^3/s^2]
%   Output:
%       a = semi major axis [km]
%       e = eccentricity
%       i = inclination [rad]
%       OM = Right Ascension of the Ascending Node (RAAN) [rad]
%       om = argument of perigee [rad]
%       th = true anomaly [rad]
%
%   Contributors:
%       Alessio Prosperi
%       Emanuele Tomassi
% -------------------------------------------------------------------------
r=norm(rr);
v=norm(vv);
a=1/(2/r-(v^2/mu));
hh=cross(rr,vv);
h=norm(hh);
ee=(cross(vv,hh))/mu-rr/r;
e=norm(ee);
i=acos((hh(3))/h);
N=(cross([0,0,1]',hh))/norm(cross([0,0,1]',hh));
if(N(2)>=0)
    OM=acos(N(1));
end
if(N(2)<0)
    OM=2*pi-acos(N(1));
end
if(ee(3)>=0)
    om=acos((N'*ee)/e);
end
if(ee(3)<0)
    om=2*pi-acos((N'*ee)/e);
end
vr=vv'*rr/r;
if(vr>=0)
    th=acos((rr'*ee)/(r*e));
end
if(vr<0)
    th=2*pi-acos((rr'*ee)/(r*e));
end