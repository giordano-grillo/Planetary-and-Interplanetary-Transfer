function dist_AU=km2AU(dist_km)
%--------------------------------------------------------------------------
% 
% Converts kilometers into astronomical units
%
% PROTOTYPE:
% dist_AU=km2AU(dist_km)
%
% INPUT:
% dist_km:   Distance expressed in kilometers
%
% OUTPUT:
% dist_AU:   Distance expressed in astronomical units
%
% CONTRIBUTORS:
% Alberto Grazzi
% Giordano Grillo
%
%--------------------------------------------------------------------------

dist_AU = dist_km/1.49597870691e+8;

end