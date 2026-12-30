function [delta_v1_norm,delta_v2_norm,v1,v1_norm,v1t,v1t_norm,v2t,delta_v_tot] = get_delta_v(t1,t2,ibody1,ibody2,mu_S)
%--------------------------------------------------------------------------
%
% INPUTS: 
% t1 = Departure time in mjd2000                                 [days]
% t2 = Arrival time                                              [days]
% ibody1 = Departure planet's identification index
% ibody2 = Arrival planet's identification index
% mu_S = Sun planetary constant                                  [km^3/s^2]
%
% OUTPUT:
% delta_v1_norm = Magnitude of departure Delta velocity          [km/s]
% delta_v2_norm = Magnitude of arrival Delta velocity            [km/s]
% v1 = Velocity of departure planet at t1                        [km/s]
% v1_norm = Magnitude of v1                                      [km/s]
% v1t = Initial transfer velocity                                [km/s]
% v1t_norm = Magnitude of v1t                                    [km/s]
% v2t = Final transfer velocity                                  [km/s]
% delta_v_tot = Total Delta velocity given by the norms of 
%               delta_v1 + delta_v2                              [km/s]
%
%--------------------------------------------------------------------------
kep1=uplanet(t1, ibody1);
[r1,v1]=kep2car(kep1(1),kep1(2),kep1(3),kep1(4),kep1(5),kep1(6),mu_S);

v1_norm=norm(v1);

kep2=uplanet(t2, ibody2);
[r2,v2]=kep2car(kep2(1),kep2(2),kep2(3),kep2(4),kep2(5),kep2(6),mu_S);

TOF=(t2-t1)*24*3600; %[s]

[at,Pt,Et,ERROR,v1t_t,v2t_t,TPAR,THETA] = lambertMR(r1,r2,TOF,mu_S,0,0,0,0);
v1t=v1t_t';
v1t_norm=norm(v1t);
v2t=v2t_t';
v2t_norm=norm(v1t);

delta_v1=v1t-v1;
delta_v2=v2-v2t;

delta_v1_norm=norm(delta_v1);
delta_v2_norm=norm(delta_v2);
delta_v_tot=delta_v1_norm+delta_v2_norm;

end