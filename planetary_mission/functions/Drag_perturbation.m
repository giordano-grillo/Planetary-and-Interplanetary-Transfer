function a_D=Drag_perturbation(state,mu,R)
%--------------------------------------------------------------------------
% Drag_perturbation: PERTURBATION MODEL FOR DRAG,   evaluates the 
%                    perturbing acceleration caused by the drag in the RSW
%                    frame (Radial -- Transversal -- Out-of-plane)
%
%   Prototype:
%       a_D=Drag_perturbation(state,mu,R)
% 
%   Input:
%       state:  vector of the keplerian elements [a,e,i,OM,om,f]
%       mu:     planetary constant (mu = mass * G) [km^3/s^2]
%       R:      Mean radius of Earth [km]
%
%   Output:
%       a_D:    perturbing acceleration
%
%   Contributors
%       Emanuele Tomassi
%       Alessio Prosperi
% -------------------------------------------------------------------------

a=state(1);
e=state(2);
f=state(6);
p=a*(1-e^2);
r=p/(1+e*cos(f));
v = sqrt(2*mu/r - mu/a);
cD = 2.1;
S_M = 0.0108;
rho = rho_air((r-R)*1000);
a_D_TNH = -0.5*rho*v^2*cD*S_M;
a_D = [((sqrt(p*mu))/(p*v))*[e*sin(f) -(1+e*cos(f));1+e*cos(f) e*sin(f)]*[a_D_TNH;0]; 0];