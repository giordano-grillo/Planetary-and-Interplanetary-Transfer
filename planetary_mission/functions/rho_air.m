function rho = rho_air(h)
%--------------------------------------------------------------------------
% rho_air: COMPUTES THE AIR DENSITY AT THE SELECTED ALTITUDE THROUGH THE
%          INTERNATIONAL STANDARD ATMOSPHERE MODEL
%
%   Prototype:
%       rho = rho_air(h)
%
%   Input:
%       h:     altitude [m]
%
%   Output:
%       rho:   air density [kg/m^3]
%
%   Contributors:
%       Alessio Prosperi
%       Emanuele Tomassi
% -------------------------------------------------------------------------

if h <= 11000                                            %inside the troposphere
    T = 15.04 - 0.00649 * h;                        
    P = (101.29) * ((T + 273.15)/288.08).^(5.256);
    rho =  P./(0.2869*(T + 273.15));
end

if (11000 < h) && ( h <= 24999)                          %inside the the lower stratosphere

    T = -56.46;
    P = 22.65 * exp(1.73 - 0.000157 * h);
    rho = P./(0.2869*(T + 273.15));
end 

if h > 25000                                            %upper stratosphere and beyond

    T = -131.21 + 0.00299 * h;
    P =  2.488 * ((T + 273.15)/216.6).^(-11.388);
    rho = P./(0.2869*(T + 273.15));
end