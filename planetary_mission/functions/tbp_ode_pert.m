function ds=tbp_ode_pert (~,s,muE,J2,Re)
%--------------------------------------------------------------------------
% tbp_ode_pert: returns the equation of motion in cartesian coordinates for
% the perturbed two-body-problem
%
%   Prototype:
%       ds=tbp_ode_pert (~,s,muE,J2,Re)
% 
%   Input:
%       s:      vector of the cartesian elements [r_vect,v_vect]
%       muE:    planetary constant (mu = mass * G) [km^3/s^2]
%       J2:     Gravitatonal field constant of the Earth
%       Re:     Mean radius of Earth [km]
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

cD = 2.1;
S_M = 0.0108;
rho = rho_air((r_norm-Re)*1000);
a_D = (-0.5*rho*(norm(v))^2*cD*S_M)*(v/norm(v));

ds=[v(1)
    v(2)
    v(3)
    -muE/r_norm^3*r(1) + 3/2*(J2*muE*Re^2)/(r_norm^4) * ( (r(1)/r_norm)*(5*(r(3)^2)/(r_norm^2) - 1) ) + a_D(1)
    -muE/r_norm^3*r(2) + 3/2*(J2*muE*Re^2)/(r_norm^4) * ( (r(2)/r_norm)*(5*(r(3)^2)/(r_norm^2) - 1) ) + a_D(2)
    -muE/r_norm^3*r(3) + 3/2*(J2*muE*Re^2)/(r_norm^4) * ( (r(3)/r_norm)*(5*(r(3)^2)/(r_norm^2) - 3) ) + a_D(3)];
end