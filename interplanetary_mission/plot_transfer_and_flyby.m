%--------------------------------------------------------------------------
%
% This script uses the dates obtained with the grid search and it 
% plots the Lambert arcs of the transfer between Mercury and Earth, 
% and between Earth and Neptune, as well as the flyby at the Earth,
% with the planet's Sphere of Influence. It also computes the time  
% of flight of said flyby.
%
%
% CONTRIBUTORS:
% Alberto Grazzi
% Giordano Grillo
%
%--------------------------------------------------------------------------
%% Initial values definition
clc
close all
clear

root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'functions'), fullfile(root, '..', 'course_toolbox'));

Np=10000;

AU=astroConstants(2);                %[km] mean distance Earth-Sun
mu_S=astroConstants(4);              %[km^3/s^2] Sun planetary constant
mu_Me=astroConstants(11);            %[km^3/s^2] Mercury planetary constant
mu_E=astroConstants(13);             %[km^3/s^2] Earth planetary constant
mu_N=astroConstants(18);             %[km^3/s^2] Neptune planetary constant

ibody_Me=1;                          %Mercury identification number
ibody_E=3;                           %Earth identification number
ibody_N=8;                           %Neptune identification number

h_atm=400;                           %[km] Earth atmosphere altitude
R_E=astroConstants(23);              %[km] Earth mean radius

%% Set of useful dates
%Dates that give delta_v=25.9250
%Dep_date=date2mjd2000([2030,2,15,18,41,5.834583342075295]);        %[days]
%Flyby_date=date2mjd2000([2039,3,26,8,33,48.773801028728330]);      %[days]
%Arr_date=date2mjd2000([2067,10,10,16,58,2.396829128265354]);       %[days]

%Dates that give delta_v=25.9222
%Dep_date=date2mjd2000([2030,8,1,22,11,29.522981643676804]);        %[days]
%Flyby_date=date2mjd2000([2030,9,14,9,33,58.075970113277280]);      %[days]
%Arr_date=date2mjd2000([2065,5,8,20,36,33.704952299594960]);        %[days]

%Dates that give delta_v=25.8976
%Dep_date=date2mjd2000([2030,5,15,6,10,41.619935631752050]);        %[days]
%Flyby_date=date2mjd2000([2040,3,26,4,6,26.148002743720987]);       %[days]
%Arr_date=date2mjd2000([2067,12,23,10,39,52.829051613807600]);      %[days]

%Dates that give delta_v=25.8798
%Dep_date=date2mjd2000([2036,8,13,9,42,52.959811985492860]);        %[days]
%Flyby_date=date2mjd2000([2036,9,25,3,34,5.496046543121391]);       %[days]
%Arr_date=date2mjd2000([2069,1,9,21,5,27.410937845706957]);         %[days]

%Dates that give delta_v=25.8740
%Dep_date=date2mjd2000([2030,8,4,7,8,6.851821839809425]);           %[days]
%Flyby_date=date2mjd2000([2030,9,15,7,28,37.655928432941410]);      %[days]
%Arr_date=date2mjd2000([2065,6,14,17,27,27.002144157886466]);       %[days]

%Dates that give delta_v=25.8294
Dep_date=date2mjd2000([2030,8,3,17,2,37.190148532390594]);          %[days]
Flyby_date=date2mjd2000([2030,9,15,2,48,54.578624367713770]);       %[days]
Arr_date=date2mjd2000([2065,7,1,11,39,30.296671986579817]);         %[days]

%% Transfer arc with minimum delta v
%Mercury position at t1 of the solution
kep1_sol=uplanet(Dep_date, ibody_Me);
[r1t,v_Me]=kep2car(kep1_sol(1),kep1_sol(2),kep1_sol(3),kep1_sol(4),kep1_sol(5),kep1_sol(6),mu_S);

%Earth position at t2 of the solution
kep2_sol=uplanet(Flyby_date, ibody_E);
[r2t,v_E]=kep2car(kep2_sol(1),kep2_sol(2),kep2_sol(3),kep2_sol(4),kep2_sol(5),kep2_sol(6),mu_S);

%Neptune position at t3 of the solution
kep3_sol=uplanet(Arr_date, ibody_N);
[r3t,v_N]=kep2car(kep3_sol(1),kep3_sol(2),kep3_sol(3),kep3_sol(4),kep3_sol(5),kep3_sol(6),mu_S);

%Time of flight of the transfer 1
TOF_sol1=(Flyby_date-Dep_date)*24*3600;
[at_sol1,Pt_sol1,Et_sol1,ERROR1,v1t1_t,v2t1_t,TPAR1,THETA1]=lambertMR(r1t,r2t,TOF_sol1,mu_S,0,0,0,0);
v1t1=v1t1_t';
v2t1=v2t1_t';

tspan_sol1=linspace(Dep_date*24*3600,Flyby_date*24*3600,Np);
options=odeset('RelTol',1e-13,'AbsTol',1e-13);
[time_sol,state_sol]=ode113(@(t,s) tbp_ode(t,s,mu_S),tspan_sol1,[r1t;v1t1],options);

rt_sol1=km2AU(state_sol(:,(1:3)));

%Time of flight of the transfer 2
TOF_sol2=(Arr_date-Flyby_date)*24*3600;
[at_sol2,Pt_sol2,Et_sol2,ERROR2,v1t_t2,v2t_t2,TPAR2,THETA2]=lambertMR(r2t,r3t,TOF_sol2,mu_S,0,0,0,0);
v1t2=v1t_t2';
v2t2=v2t_t2';

tspan_sol2=linspace(Flyby_date*24*3600,Arr_date*24*3600,Np);
options=odeset( 'RelTol', 1e-13, 'AbsTol', 1e-13);
[time_sol2,state_sol2]=ode113(@(t,s) tbp_ode(t,s,mu_S),tspan_sol2,[r2t;v1t2],options);

rt_sol2=km2AU(state_sol2(:,(1:3)));

%Delta v departure and arrival
delta_v_dep=v1t1-v_Me;
delta_v_dep_norm=norm(delta_v_dep);

delta_v_arr=v_N-v2t2;
delta_v_arr_norm=norm(delta_v_arr);

%% Mercury, Earth and Neptune motion during transfer
tspan_mot=linspace(Dep_date,Flyby_date,Np);
tspan_mot2=linspace(Dep_date,Arr_date,Np);
r1_mot=zeros(Np,3);
r2_mot=zeros(Np,3);
r3_mot=zeros(Np,3);

for i=1:Np
    kep1_mot=uplanet(tspan_mot(i), ibody_Me);
    r1_mot(i,:)=km2AU(kep2car(kep1_mot(1),kep1_mot(2),kep1_mot(3),...
                              kep1_mot(4),kep1_mot(5),kep1_mot(6),mu_S));
    kep2_mot=uplanet(tspan_mot(i), ibody_E);
    r2_mot(i,:)=km2AU(kep2car(kep2_mot(1),kep2_mot(2),kep2_mot(3),...
                              kep2_mot(4),kep2_mot(5),kep2_mot(6),mu_S));
    kep3_mot=uplanet(tspan_mot2(i), ibody_N);
    r3_mot(i,:)=km2AU(kep2car(kep3_mot(1),kep3_mot(2),kep3_mot(3),...
                              kep3_mot(4),kep3_mot(5),kep3_mot(6),mu_S));
end
    
%% Mercury, Earth and Neptune remaining motion to make a complete orbit
T1=((2*pi)*sqrt((kep1_sol(1)^3)/mu_S))/(24*3600);                  %[days]
T2=((2*pi)*sqrt((kep2_sol(1)^3)/mu_S))/(24*3600);                  %[days]
T3=((2*pi)*sqrt((kep3_sol(1)^3)/mu_S))/(24*3600);                  %[days]
tspan1_rem=linspace(Flyby_date,T1+Dep_date,Np);
tspan2_rem=linspace(Flyby_date,T2+Dep_date,Np);
tspan3_rem=linspace(Arr_date,T3+Dep_date,Np);
r1_rem=zeros(Np,3);
r2_rem=zeros(Np,3);
r3_rem=zeros(Np,3);

for i=1:Np
    kep1_rem=uplanet(tspan1_rem(i), ibody_Me);
    r1_rem(i,:)=km2AU(kep2car(kep1_rem(1),kep1_rem(2),kep1_rem(3),...
                              kep1_rem(4),kep1_rem(5),kep1_rem(6),mu_S));
    kep2_rem=uplanet(tspan2_rem(i), ibody_E);
    r2_rem(i,:)=km2AU(kep2car(kep2_rem(1),kep2_rem(2),kep2_rem(3),...
                              kep2_rem(4),kep2_rem(5),kep2_rem(6),mu_S));   
    kep3_rem=uplanet(tspan3_rem(i), ibody_N);
    r3_rem(i,:)=km2AU(kep2car(kep3_rem(1),kep3_rem(2),kep3_rem(3),...
                              kep3_rem(4),kep3_rem(5),kep3_rem(6),mu_S));
end

%% Lambert arcs plot
figure()
hold on
plot3(r1_rem(:,1),r1_rem(:,2), r1_rem(:,3),'--',...
      'color' ,[0.5 0.5 0.5],'LineWidth',2)
plot3(r1_mot(:,1),r1_mot(:,2), r1_mot(:,3),...
      'color' ,[0.5 0.5 0.5],'LineWidth',2)
plot3(r2_rem(:,1),r2_rem(:,2), r2_rem(:,3),'--',...
      'color' ,[0, 0.4470, 0.7410],'LineWidth',2)
plot3(r2_mot(:,1),r2_mot(:,2), r2_mot(:,3),...
      'color' ,[0, 0.4470, 0.7410],'LineWidth',2)
plot3(r3_rem(:,1),r3_rem(:,2), r3_rem(:,3),'--',...
      'color', [0.1 0.7 0.8],'LineWidth',2)
plot3(r3_mot(:,1),r3_mot(:,2), r3_mot(:,3),...
      'color' ,[0.1 0.7 0.8],'LineWidth',2)
plot3(rt_sol1(:,1),rt_sol1(:,2), rt_sol1(:,3),...
      'color' ,[0.8500 0.3250 0.0980],'LineWidth',2)
plot3(rt_sol2(:,1),rt_sol2(:,2), rt_sol2(:,3),...
      'color' ,[0.4660 0.6740 0.1880],'LineWidth',2)
scatter3(r1_mot(1,1),r1_mot(1,2),r1_mot(1,3),'MarkerEdgeColor','k',...
         'MarkerFaceColor',[0.5 0.5 0.5],'SizeData',15)
scatter3(r1_mot(Np,1),r1_mot(Np,2),r1_mot(Np,3),'MarkerEdgeColor','k',...
         'MarkerFaceColor',[0.5 0.5 0.5],'SizeData',15)
scatter3(r2_mot(1,1),r2_mot(1,2),r2_mot(1,3),'MarkerEdgeColor',...
         'k','MarkerFaceColor',[0, 0.4470, 0.7410],'SizeData',15)
scatter3(r2_mot(Np,1),r2_mot(Np,2),r2_mot(Np,3),'MarkerEdgeColor',...
         'k','MarkerFaceColor',[0, 0.4470, 0.7410],'SizeData',15)
scatter3(r3_mot(1,1),r3_mot(1,2),r3_mot(1,3),'MarkerEdgeColor',...
         'k','MarkerFaceColor',[0.1 0.7 0.8],'SizeData',15)
scatter3(r3_mot(Np,1),r3_mot(Np,2),r3_mot(Np,3),'MarkerEdgeColor',...
         'k','MarkerFaceColor',[0.1 0.7 0.8],'SizeData',15)
scatter3(0,0,0,'MarkerEdgeColor',...
        [1 1 0],'MarkerFaceColor',[1 1 0],'SizeData',70)
xlabel("x [AU]")
ylabel("y [AU]")
zlabel("z [AU]")
title("Mercury-Earth-Neptune Transfer")
legend("Mercury remaining motion","Mercury motion during transfer",...
       "Earth remaining motion","Earth motion during transfer",...
       "Neptune remaining motion","Neptune motion during transfer",...
       "Mercury-Earth Lambert arc","Earth-Neptune Lambert arc",...
       "Location","NorthWest")
axis equal
grid on

%% Flyby/Gravity assist 
%Delta v given by gravity of Earth and the engine together
delta_v_tot_flyby=v1t2-v2t1;
delta_v_tot_flyby_norm=norm(delta_v_tot_flyby);

%Relative velocities wrt Earth before and after flyby/gravity assist
v_inf_minus=v2t1-v_E;
v_inf_plus=v1t2-v_E;

%Gravity assist Delta v given at perigee
delta=acos(dot(v_inf_minus,v_inf_plus)/(norm(v_inf_minus)*norm(v_inf_plus)));
delta_deg=rad2deg(delta);

fun= @(x) (asin(1./(1+((x.*dot(v_inf_minus,v_inf_minus))./mu_E)))+...
           asin(1./(1+((x.*dot(v_inf_plus,v_inf_plus))./mu_E)))-delta);

rp_norm=fzero(fun,(R_E+h_atm));
hp=rp_norm-R_E;

vp_minus_norm=sqrt(2*(norm(v_inf_minus)^2/2+(mu_E/rp_norm)));
vp_plus_norm=sqrt(2*(norm(v_inf_plus)^2/2+(mu_E/rp_norm)));
delta_v_ga_norm=vp_plus_norm-vp_minus_norm;
free_delta_v_norm=delta_v_tot_flyby_norm-delta_v_ga_norm;

%Gravity assist plot
h_dir=cross(v_inf_minus,v_inf_plus)/norm(cross(v_inf_minus,v_inf_plus));

dir_v_inf_minus=v_inf_minus/norm(v_inf_minus);
half_delta_minus=asin(1/(1+(rp_norm*dot(v_inf_minus,v_inf_minus))));

y_dir=rodrigues(dir_v_inf_minus,h_dir,half_delta_minus);

x_dir=cross(y_dir,h_dir);

rp=rp_norm.*x_dir;
vp_minus=vp_minus_norm.*y_dir;
vp_plus=vp_plus_norm.*y_dir;

%% Time of Flight of Fly-By
%Hyperbola before ga
h_hyp_minus=cross(rp,vp_minus);
e_hyp_minus=1+((rp_norm*dot(v_inf_minus,v_inf_minus))/mu_E);
e_hyp_minus_check=(dot(h_hyp_minus,h_hyp_minus)/(rp_norm*mu_E))-1;
a_hyp_minus=rp_norm/(1-e_hyp_minus);

G=astroConstants(1);
m_S=mu_S/G;
m_E=mu_E/G;
rSOI_E=AU*((m_E/m_S)^(2/5));
Th1=acos(norm(h_hyp_minus)^2/(rSOI_E*mu_E*e_hyp_minus)-(1/e_hyp_minus));
F_minus=2*atanh(tan(Th1/2)/sqrt((e_hyp_minus+1)/(e_hyp_minus-1)));

deltaT_1=(e_hyp_minus*sinh(F_minus)-F_minus)*sqrt((-a_hyp_minus)^3/mu_E);

%Hyperbola after ga
h_hyp_plus=cross(rp,vp_plus);
e_hyp_plus=1+((rp_norm*dot(v_inf_plus,v_inf_plus))/mu_E);
e_hyp_plus_check=(dot(h_hyp_plus,h_hyp_plus)/(rp_norm*mu_E))-1;
a_hyp_plus=rp_norm/(1-e_hyp_plus);

Th2=acos(norm(h_hyp_plus)^2/(rSOI_E*mu_E*e_hyp_plus)-1/e_hyp_plus);
F_plus=2*atanh(tan(Th2/2)/sqrt((e_hyp_plus+1)/(e_hyp_plus-1)));
deltaT_2=(e_hyp_plus*sinh(F_plus)-F_plus)*sqrt((-a_hyp_plus)^3/mu_E);

%Time that takes the spacecraft to go through the SOI of Earth
flyby_time=deltaT_1+deltaT_2;                                          %[s]

%Hyperbola propagation
options=odeset('RelTol',1e-13,'AbsTol',1e-13);

t_hyp_minus=linspace(0, -deltaT_1, Np); 
t_hyp_plus=linspace(0, deltaT_2, Np); 

[time_minus_SOI,state_minus_SOI]=ode113(@(t,s) tbp_ode(t,s,mu_E),t_hyp_minus,[rp;vp_minus],options);
[time_plus_SOI,state_plus_SOI]=ode113(@(t,s) tbp_ode(t,s,mu_E),t_hyp_plus,[rp;vp_plus],options);

%SOI for plot
[X_u,Y_u,Z_u]=sphere(50);
X_SOI=X_u.*(rSOI_E/R_E);
Y_SOI=Y_u.*(rSOI_E/R_E);
Z_SOI=Z_u.*(rSOI_E/R_E);

figure()
earth_example
hold on
plot3(state_minus_SOI(:,1)/R_E, state_minus_SOI(:,2)/R_E, state_minus_SOI(:,3)/R_E,...
      'color',[0.8500 0.3250 0.0980],'LineWidth',2)
plot3(state_plus_SOI(:,1)/R_E, state_plus_SOI(:,2)/R_E, state_plus_SOI(:,3)/R_E,...
      'color',[0.4660 0.6740 0.1880],'LineWidth',2)
quiver3(0,0,0,v_E(1)/10,v_E(2)/10,v_E(3)/10,'-k','LineWidth',2)
lightGrey = 0.9*[1 1 1];
surface(X_SOI,Y_SOI,Z_SOI,'FaceColor','none','EdgeColor',lightGrey)

title("Earth's Sphere of Influence")
legend('Hyperbolic orbit before flyby','Hyperbolic orbit after flyby',...
       'Location','Best')
xlabel("x [R_E]")
ylabel("y [R_E]")
zlabel("z [R_E]")
axis equal
grid on

%% Hyperbola plot
vinfmdir=v_inf_minus/norm(v_inf_minus);
vinfpdir=v_inf_plus/norm(v_inf_plus);

%Hyperbola propagation
options=odeset('RelTol',1e-13,'AbsTol',1e-13);

t_hyp_minus=linspace(0, -1000, Np); 
t_hyp_plus=linspace(0, 1000, Np); 

[time_minus,state_minus]=ode113(@(t,s) tbp_ode(t,s,mu_E),t_hyp_minus,[rp;vp_minus],options);
[time_plus,state_plus]=ode113(@(t,s) tbp_ode(t,s,mu_E),t_hyp_plus,[rp;vp_plus],options);

rp_dir=rp/rp_norm;
c_hyp_minus=(rp_norm-a_hyp_minus)*rp_dir;
c_hyp_plus=(rp_norm-a_hyp_plus)*rp_dir;

asym_plot_minus=[state_minus_SOI(Np,1) c_hyp_minus(1)
                 state_minus_SOI(Np,2) c_hyp_minus(2)
                 state_minus_SOI(Np,3) c_hyp_minus(3)];
asym_plot_plus=[state_plus_SOI(Np,1) c_hyp_plus(1)
                state_plus_SOI(Np,2) c_hyp_plus(2)
                state_plus_SOI(Np,3) c_hyp_plus(3)];

figure()
earth_example
hold on
plot3(state_minus(:,1)/R_E, state_minus(:,2)/R_E, state_minus(:,3)/R_E,...
      'color',[0.8500 0.3250 0.0980], 'LineWidth',2)
plot3(state_plus(:,1)/R_E, state_plus(:,2)/R_E, state_plus(:,3)/R_E,...
      'color',[0.4660 0.6740 0.1880], 'LineWidth',2)
plot3(asym_plot_minus(1,:)/R_E,asym_plot_minus(2,:)/R_E,asym_plot_minus(3,:)/R_E,...
      '--k','LineWidth',1)
plot3(asym_plot_plus(1,:)/R_E,asym_plot_plus(2,:)/R_E,asym_plot_plus(3,:)/R_E,'--',...
      'color',[0.5 0.5 0.5],'LineWidth',1)
quiver3(0,0,0,v_E(1)/15,v_E(2)/15,v_E(3)/15,'color',[0, 0.4470, 0.7410],'LineWidth',2)
title('Flyby at Earth')
legend('Hyperbolic orbit before flyby','Hyperbolic orbit after flyby',...
       'Incoming Hyperbola Asymptote','Outgoing Hyperbola Asymptote',...
       'V_{Earth}','Location','Best')
xlabel("x [R_E]")
ylabel("y [R_E]")
zlabel("z [R_E]")
axis([-2 2 -2 2 -1.5 1.5])
grid on

%Hyperbola propagation in Perifocal frame
rp_pf=[rp_norm; 0; 0];
vp_minus_pf=[0; vp_minus_norm; 0];
vp_plus_pf=[0; vp_plus_norm; 0];

c_hyp_minus_pf=[norm(c_hyp_minus); 0; 0];
c_hyp_plus_pf=[norm(c_hyp_plus); 0; 0];

t_hyp_minus_pf=linspace(0, -deltaT_1, Np); 
t_hyp_plus_pf=linspace(0, deltaT_2, Np); 

[time_minus_pf,state_minus_pf]=ode113(@(t,s) tbp_ode(t,s,mu_E),t_hyp_minus_pf,[rp_pf;vp_minus_pf],options);
[time_plus_pf,state_plus_pf]=ode113(@(t,s) tbp_ode(t,s,mu_E),t_hyp_plus_pf,[rp_pf;vp_plus_pf],options);

asym_plot_minus_pf=[state_minus_pf(Np,1) c_hyp_minus_pf(1)
                    state_minus_pf(Np,2) c_hyp_minus_pf(2)];
asym_plot_plus_pf=[state_plus_pf(Np,1) c_hyp_plus_pf(1)
                   state_plus_pf(Np,2) c_hyp_plus_pf(2)];

figure()
hold on
plot(state_minus_pf(:,1)/R_E,state_minus_pf(:,2)/R_E,'color',[0.8500 0.3250 0.0980],'LineWidth',2)
plot(state_plus_pf(:,1)/R_E,state_plus_pf(:,2)/R_E,'color',[0.4660 0.6740 0.1880],'LineWidth',2)
plot(asym_plot_minus_pf(1,:)/R_E,asym_plot_minus_pf(2,:)/R_E,...
      '--k','LineWidth',1)
plot(asym_plot_plus_pf(1,:)/R_E,asym_plot_plus_pf(2,:)/R_E,'--',...
      'color',[0.5 0.5 0.5],'LineWidth',1)
plot(0,0,'.b','MarkerSize',10)
title('Hyperbolic Trajectory on Perifocal Frame')
legend('Hyperbolic orbit before flyby','Hyperbolic orbit after flyby',...
       'Incoming Hyperbola Asymptote','Outgoing Hyperbola Asymptote',...
       'Focus of Flyby Hyperbola','Location','Best')
xlabel("x [R_E]")
ylabel("y [R_E]")
axis([-2 2 -2 2])
grid on

%% Velocity Triangles
figure()
hold on
grid on
axis equal
quiver3(0,0,0,v_E(1),v_E(2),v_E(3),'r','LineWidth',2,...
       'MaxHeadSize',0.1,'AutoScaleFactor',1)
quiver3(v_E(1),v_E(2),v_E(3),v_inf_minus(1),v_inf_minus(2),v_inf_minus(3),'g','LineWidth',2,...
       'MaxHeadSize',0.1,'AutoScaleFactor',1)
quiver3(0,0,0,v2t1(1),v2t1(2),v2t1(3),'b','LineWidth',2,...
       'MaxHeadSize',0.1,'AutoScaleFactor',1)
quiver3(v_E(1),v_E(2),v_E(3),v_inf_plus(1),v_inf_plus(2),v_inf_plus(3),'m','LineWidth',2,...
       'MaxHeadSize',0.1,'AutoScaleFactor',1)
quiver3(0,0,0,v1t2(1),v1t2(2),v1t2(3),'c','LineWidth',2,...
       'MaxHeadSize',0.1,'AutoScaleFactor',1)
quiver3(v2t1(1),v2t1(2),v2t1(3),delta_v_tot_flyby(1),delta_v_tot_flyby(2),delta_v_tot_flyby(3),...
       'k','LineWidth',2,'MaxHeadSize',0.5,'AutoScaleFactor',1)
title('Velocity Triangles')
xlabel('V_x [km/s]')
ylabel('V_y [km/s]')
zlabel('V_z [km/s]')
legend('V_{Earth}','v_\infty^-','V^-','v_\infty^+','V^+','{\Delta}v','Location','Best')
