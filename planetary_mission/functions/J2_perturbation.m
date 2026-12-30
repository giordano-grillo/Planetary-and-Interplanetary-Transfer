function a_J2=J2_perturbation(state,J2,mu,R)
%--------------------------------------------------------------------------
% J2_perturbation: PERTURBATION MODEL FOR J2 - evaluates the perturbing 
%                  acceleration caused by J2 in the RSW frame (Radial -- 
%                  Transversal -- Out-of-plane)
%   
%   Prototype:
%       a_J2=J2_perturbation(state,J2,mu,R)
% 
%   Input:
%       state:  vector of the keplerian elements [a,e,i,OM,om,f]
%       J2:     Gravitatonal field constant of the Earth
%       mu:     planetary constant (mu = mass * G) [km^3/s^2]
%       R:      Mean radius of Earth [km]
%
%   Output:
%       a_J2:    perturbing acceleration
%
%   Contributors:
%       Emanuele Tomassi
%       Alessio Prosperi
% -------------------------------------------------------------------------
a=state(1);
e=state(2);
i=state(3);
om=state(5);
f=state(6);
p=a*(1-e^2);
r=p/(1+e*cos(f));
a_J2=-(3/2)*(J2*mu*R^2)/(r^4)*[1-3*((sin(i))^2)*((sin(f+om))^2);((sin(i))^2)*sin(2*(f+om));(sin(2*i))*sin(f+om)];