function [r_vect,v_vect] = kep2car (a,e,i,OM,om,th,mu)
%--------------------------------------------------------------------------
%
% This code provides a conversion from Keplerian Parameters to cartesian coordinates 
% (r_vect) and velocities (v_vect) vectors of the orbit.
%
% PROTOTYPE:
% [r_vect,v_vect]=kep2car(a,e,i,OM,om,th,mu)
%
% INPUT:
% a                 Semi-Major Axis           [km]
% e                 Eccentricity              [-]
% i                 Inclination               [rad]
% OM                RAAN                      [rad]
% om                Argument of Periapsis     [rad]
% th                True Anomaly              [rad]
% mu                Planetary Constant        [km^3/s^2]
%
% OUTPUT:
% r_vect            Position Vector           [km]
% v_vect            Velocity Vector           [km/s]
%
% CONTRIBUTORS:
% Alberto Grazzi
% Giordano Grillo
%
%--------------------------------------------------------------------------
%% Conversion
%Semi-Latus Rectum
p = a*(1-e.^2);
%Radial Distance
r=p/(1+e*cos(th));
%Position and Velocity Vectors in Perifocal Coordinates
r_pf = r*[cos(th);sin(th);0];
v_pf = sqrt(mu/p)*[-sin(th);e+cos(th);0];
%Rotation Matrix
R = [cos(om)*cos(OM)-sin(om)*cos(i)*sin(OM) -sin(om)*cos(OM)-cos(om)*cos(i)*sin(OM) sin(i)*sin(OM);
     cos(om)*sin(OM)+sin(om)*cos(i)*cos(OM) -sin(om)*sin(OM)+cos(om)*cos(i)*cos(OM) -sin(i)*cos(OM);
     sin(om)*sin(i)                         cos(om)*sin(i)                          cos(i)];
%Position and Velocity Vectors in Cartesian Coordinates
r_vect = R*r_pf;
v_vect = R*v_pf;

end
