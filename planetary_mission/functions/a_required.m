function a = a_required(om_E, m, k)
%--------------------------------------------------------------------------
% a_required: CALCULATES THE SEMI-MAJOR AXIS REQUIRED FOR A REPEATING 
%             GROUND TRACK
%
%   Prototype:
%       a = a_required(om_E, m, k)
%
%   Input:
%       om_E = angular velocity earth rotation [rad/s]
%       m = number of earth revolutions
%       k = number of satellite revolutions
%   Output:
%       a = required semi major axis [km]
%
%   Contributors:
%       Alessio Prosperi
%       Emanuele Tomassi
% -------------------------------------------------------------------------

mu_E = astroConstants(13);
n = om_E*k/m;
a = (mu_E/((n)^2))^(1/3);

end