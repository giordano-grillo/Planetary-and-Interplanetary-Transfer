function ds=tbp_ode (~,s,mu)
%--------------------------------------------------------------------------
% tbp_ode: returns the equation of motion in cartesian coordinates
%
%   Prototype:
%       ds=tbp_ode (~,s,mu)
% 
%   Input:
%       s:      vector of the cartesian elements [r_vect,v_vect]
%       mu:     planetary constant (mu = mass * G) [km^3/s^2]
%
%   Output:
%       ds:    state vector
%
%   Contributors
%       Emanuele Tomassi
%       Alessio Prosperi
% -------------------------------------------------------------------------

r=s(1:3); %[km]
v=s(4:6); %[km/s]

r_norm=norm(r);

ds=[v(1)
    v(2)
    v(3)
    -mu/r_norm^3*r(1)
    -mu/r_norm^3*r(2)
    -mu/r_norm^3*r(3)];

end