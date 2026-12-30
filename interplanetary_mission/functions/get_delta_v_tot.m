function delta_v_tot = get_delta_v_tot(t1,t2,t3,ibody1,ibody2,ibody3,mu_S,mu_2,R_2,h_atm)
%--------------------------------------------------------------------------
%
% This function evaluates the total delta velocity for a transfer between
% three planets, considering a gravity assist (or a flyby) at the second planet.
%
% PROTOTYPE:
% delta_v_tot = get_delta_v_tot(t1,t2,t3,ibody1,ibody2,ibody3,mu_S,mu_2,R_2,h_atm)
%
% INPUTS: 
% t1 = Departure time in mjd2000                                 [days]
% t2 = Flyby time in mjd2000                                     [days]
% t3 = Arrival time in mjd2000                                   [days]
% ibody1 = Departure planet's identification index
% ibody2 = Flyby planet's identification index
% ibody3 = Arrival planet's identification index
% mu_S = Sun planetary constant                                  [km^3/s^2]
% mu_2 = Flyby planet planetary constant                         [km^3/s^2]
% R_2 = Flyby planet mean radius                                 [km]
% h_atm = Atmosphere altitude of flyby planet                    [km]
%
% OUTPUT:
% delta_v_tot = Total delta velocity given by delta_v departure +
%               delta_v gravity assist + delta_v arrival         [km/s]
%
% CONTRIBUTORS:
% Alberto Grazzi
% Giordano Grillo
%
%--------------------------------------------------------------------------
kep1=uplanet(t1, ibody1);
[r1,v1]=kep2car(kep1(1),kep1(2),kep1(3),kep1(4),kep1(5),kep1(6),mu_S);

kep2=uplanet(t2, ibody2);
[r2,v2]=kep2car(kep2(1),kep2(2),kep2(3),kep2(4),kep2(5),kep2(6),mu_S);

kep3=uplanet(t3, ibody3);
[r3,v3]=kep2car(kep3(1),kep3(2),kep3(3),kep3(4),kep3(5),kep3(6),mu_S);

TOF_1=(t2-t1)*24*3600; %[s] time of flight first transfer obit 
TOF_2=(t3-t2)*24*3600; %[s] time of flight second transfer obit 

%Finding first tranfer orbit
[~,~,~,~,v1t1_t,v2t1_t,~,~] = lambertMR(r1,r2,TOF_1,mu_S,0,0,0,2);
v1t1=v1t1_t'; %[km/s] initial velocity of first transfer orbit
v2t1=v2t1_t'; %[km/s] final velocity of first transfer orbit (before ga)

%Finding second tranfer orbit
[~,~,~,~,v1t2_t,v2t2_t,~,~] = lambertMR(r2,r3,TOF_2,mu_S,0,0,0,2);
v1t2=v1t2_t'; %[km/s] initial velocity of second transfer orbit(after ga)
v2t2=v2t2_t'; %[km/s] final velocity of second transfer orbit 

%Delta velocity departure
delta_v_dep=v1t1-v1;
delta_v_dep_norm=norm(delta_v_dep);

%Delta velocity arrival
delta_v_arr=v3-v2t2;
delta_v_arr_norm=norm(delta_v_arr);

%Delta velocity ga (gravity assist)
delta_v_ga_norm = get_delta_v_ga(v2t1,v1t2,v2,mu_2,R_2,h_atm);

%Total Delta velocity
delta_v_tot=delta_v_dep_norm+delta_v_ga_norm+delta_v_arr_norm;

end