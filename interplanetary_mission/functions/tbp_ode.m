function ds=tbp_ode (~,s,mu)
%tbp_ode Differential Equation for the Two-Body Problem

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

% To do the perturbed version we only need to add the a_j term into the
% last three of ds, being a_j an acceleration, so the derivative of the
% velocity