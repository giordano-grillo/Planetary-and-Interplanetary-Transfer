function [rr,vv]=kep2car(a,e,i,OM,om,th,mu)
%--------------------------------------------------------------------------
% kep2car: FROM KEPLERIAN ELEMENTS TO CARTESIAN COORDINATES
%
%   Prototype:
%       [rr,vv]=kep2car(a,e,i,OM,om,th,mu)
%
%   Input:
%       a = semi major axis [km]
%       e = eccentricity
%       i = inclination [rad]
%       OM = Right Ascension of the Ascending Node (RAAN) [rad]
%       om = argument of perigee [rad]
%       th = true anomaly [rad]
%       mu = planetary constant (mu = mass * G) [km^3/s^2]
%   Output:
%       rr = position vector [km]
%       vv = velocity vector [km/s]
%
%   Contributors:
%       Alessio Prosperi
%       Emanuele Tomassi
% -------------------------------------------------------------------------
ROM=[cos(OM),sin(OM),0;-sin(OM),cos(OM),0;0,0,1];
Ri=[1,0,0;0,cos(i),sin(i);0,-sin(i),cos(i)];
Rom=[cos(om),sin(om),0;-sin(om),cos(om),0;0,0,1];
p=a*(1-e^2);
r=p/(1+e*cos(th));
rrr=r*[cos(th);sin(th);0];
vvv=sqrt(mu/p)*[-sin(th);e+cos(th);0];
T=Rom*Ri*ROM;
rr=T'*rrr;
vv=T'*vvv;