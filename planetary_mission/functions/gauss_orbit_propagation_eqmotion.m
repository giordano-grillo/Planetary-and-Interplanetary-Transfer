function d_state=gauss_orbit_propagation_eqmotion(t,state,mu,J2,R)
%--------------------------------------------------------------------------
% gauss_orbit_propagation_eqmotion: returns the equation of motion of Gauss
%                                   planetary equation
%
%   Prototype:
%       d_state = gauss_orbit_propagation_eqmotion(t,state,mu,J2,R)
% 
%   Input:
%       t:      time
%       state:  vector of the keplerian elements [a,e,i,OM,om,f]
%       mu:     planetary constant (mu = mass * G) [km^3/s^2]
%       J2:     Gravitatonal field constant of the Earth
%       R:      Mean radius of Earth [km]
%
%   Output:
%       d_state:    state vector
%
%   Contributors
%       Emanuele Tomassi
%       Alessio Prosperi
% -------------------------------------------------------------------------

a_pert = J2_perturbation(state,J2,mu,R) + Drag_perturbation(state,mu,R);

a=state(1);
e=state(2);
i=state(3);
OM=state(4);
om=state(5);
f=state(6);
a_r=a_pert(1);
a_s=a_pert(2);
a_w=a_pert(3);
p=a*(1-e^2);
h=sqrt(p*mu);
r=p/(1+e*cos(f));

da=2*a^2/h*(e*a_r*sin(f)+p*a_s/r);
de=1/h*(p*a_r*sin(f)+((p+r)*cos(f)+r*e)*a_s);
di=r*a_w*cos(f+om)/h;
dOM=r*a_w*sin(f+om)/(h*sin(i));
dom=1/(h*e)*(-p*a_r*cos(f)+(p+r)*a_s*sin(f))-r*sin(f+om)*cos(i)*a_w/(h*sin(i));
df=h/r^2+1/(e*h)*(p*a_r*cos(f)-(p+r)*a_s*sin(f));
d_state=[da;de;di;dOM;dom;df];
end