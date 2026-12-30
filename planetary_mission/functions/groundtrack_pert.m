function [alpha, delta, lon, lat] = groundtrack_pert(kep_el, lon_green_i, t_vect)
%--------------------------------------------------------------------------
% groundtrack: FUNCTION TO PLOT THE GROUND TRACK OF A GIVEN ORBIT PERTURBED 
%              BY J2 AND DRAG
%
%   Prototype:
%       [alpha, delta, lon, lat] = groundtrack(kep_el, lon_green_i, t_vect)
%
%   Inputs:
%       kep_el:      vector that contains keplerian elements: [a, e, i, OM, om, M]
%       lon_green_i: Longitude of Greenwich meridian at initial time in
%                    degrees
%       t_vect:      Vector of times at which the ground track will be computed
%
%   Output:
%       alpha:   right ascension in Earth Centred Equatorial Inertial frame
%       delta:   declination in Earth Centred Equatorial Inertial frame
%       lon:     longitude with respect to rotating Earth (0 deg at Greenwich meridian)
%       lat:     latitude with respect to rotating Earth
%
%   Contributors:
%       Emanuele Tomassi
%       Alessio Prosperi
% -------------------------------------------------------------------------

mu_E=astroConstants(13);
J2 = astroConstants(9);
R_E = astroConstants(23);
om_E = 15.04/3600;    %[deg/s]
[r0, v0] = kep2car(kep_el(1),kep_el(2),kep_el(3),kep_el(4),kep_el(5),kep_el(6),mu_E);
options=odeset('RelTol', 1e-13, 'AbsTol', 1e-14);
[~, state]=ode113(@(t,s) tbp_ode_pert(t,s,mu_E,J2,R_E), t_vect, [r0; v0], options);

alpha = [];
delta = [];
lon = [];
lat = [];

for i = 1:length(t_vect)
    delta = [delta, asin(state(i,3)/sqrt((state(i,1))^2+(state(i,2))^2+(state(i,3))^2))];
    if state(i,2) > 0
        alpha = [alpha, acos((state(i,1)/sqrt((state(i,1))^2+(state(i,2))^2+(state(i,3))^2))/(cos(delta(i))))];
    else
        alpha = [alpha, 2*pi - acos((state(i,1)/sqrt((state(i,1))^2+(state(i,2))^2+(state(i,3))^2))/(cos(delta(i))))];
    end
    theta_G = lon_green_i + om_E*(t_vect(i) - t_vect(1));   %deg
    if (i > 1) && ((lon(end)) < 180) && (((wrapTo360(rad2deg(alpha(i)) - theta_G))) > 180) && kep_el(3) <= pi/2
        lon = [lon, NaN];
        lat = [lat, NaN];
        lon = [lon, wrapTo360(rad2deg(alpha(i)) - theta_G)];
        lat = [lat, rad2deg(delta(i))];
    elseif (i > 1) && ((lon(end)) > 180) && (((wrapTo360(rad2deg(alpha(i)) - theta_G))) < 180) && kep_el(3) > pi/2
        lon = [lon, NaN];
        lat = [lat, NaN];
        lon = [lon, wrapTo360(rad2deg(alpha(i)) - theta_G)];
        lat = [lat, rad2deg(delta(i))];
    else
        lon = [lon, wrapTo360(rad2deg(alpha(i)) - theta_G)];
        lat = [lat, rad2deg(delta(i))];
    end
end

for i = 1:length(lon)
    if lon(i) > 180 && ~isnan(lon(i))
        lon(i) = lon(i) - 360;
    end
end

end

