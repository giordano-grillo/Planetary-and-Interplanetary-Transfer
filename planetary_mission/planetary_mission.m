%--------------------------------------------------------------------------
% PLANETARY MISSION
%   Computes the ground track analysis and the orbit propagation
%
%   Contributors:
%       Emanuele Tomassi
%       Alessio Prosperi
%--------------------------------------------------------------------------

clear;
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'functions'), fullfile(root, '..', 'course_toolbox'));

clc;
close all;

%% orbit representation
kep_el = [17766, 0.6236, deg2rad(19.5809), deg2rad(180), deg2rad(50), deg2rad(0)];
a_guess = kep_el(1);

muE=astroConstants(13);
[r0,v0] = kep2car(kep_el(1),kep_el(2),kep_el(3),kep_el(4),kep_el(5),kep_el(6),muE);
tspan = linspace(0,1.1*2*pi*sqrt((kep_el(1))^3/astroConstants(13)), 1000);
options=odeset('RelTol', 1e-13, 'AbsTol', 1e-14);
[~, state]=ode113(@(t,s) tbp_ode(t,s,muE), tspan, [r0; v0], options);
figure
plot3(state(:,1), state(:,2), state(:,3), 'r', 'linewidth', 2);
hold on
grid on;
axis equal;
earth_example
xlabel("x [km]");
ylabel("y [km]");
zlabel("z [km]");
title('Orbit representation')

%% ground track normal
lon_green_i = 0;
T = 2*pi*sqrt((kep_el(1))^3/astroConstants(13));
t_vect_1 = linspace(0,T, 1000);
t_vect_2 = linspace(0,24*60*60, 10000);
t_vect_3 = linspace(0,10*24*60*60, 10000);

[~, ~, lon1, lat1] = groundtrack(kep_el, lon_green_i, t_vect_1);
[~, ~, lon_1d, lat_1d] = groundtrack(kep_el, lon_green_i, t_vect_2);
[~, ~, lon_10d, lat_10d] = groundtrack(kep_el, lon_green_i, t_vect_3);

figure
A = imread('1024px-Land_ocean_ice_2048.jpg');
image([-180 180],[90 -90],A);
set(gca,'YDir','normal')
hold on;
plot(lon1, lat1, 'g', 'LineWidth', 1);
plot(lon1(1), lat1(1), 'or', 'MarkerSize', 10, 'LineWidth', 4);
plot(lon1(end), lat1(end), 'xr', 'MarkerSize', 10, 'LineWidth', 4);
grid on
axis equal
xlim([-180 180]);
ylim([-90 90]);
xticks([-180 -150 -120 -90 -60 -30 0 30 60 90 120 150 180]);    % define x ticks
yticks([-90 -60 -30 0 30 60 90]);      % define y ticks
xlabel('Longitude [deg]');
ylabel('Latitude [deg]');
legend('Ground track','Initial point','Final point', 'Location', 'NorthOutside','Orientation','horizontal');
title('Ground Track unperturbed - 1 orbit')

figure
A = imread('1024px-Land_ocean_ice_2048.jpg');
image([-180 180],[90 -90],A);
set(gca,'YDir','normal')
hold on;
plot(lon_1d, lat_1d, 'g', 'LineWidth', 1);
plot(lon_1d(1), lat_1d(1), 'or', 'MarkerSize', 10, 'LineWidth', 4);
plot(lon_1d(end), lat_1d(end), 'xr', 'MarkerSize', 10, 'LineWidth', 4);
grid on
axis equal
xlim([-180 180]);
ylim([-90 90]);
xticks([-180 -150 -120 -90 -60 -30 0 30 60 90 120 150 180]);    % define x ticks
yticks([-90 -60 -30 0 30 60 90]);      % define y ticks
xlabel('Longitude [deg]');
ylabel('Latitude [deg]');
legend('Ground track','Initial point','Final point', 'Location', 'NorthOutside','Orientation','horizontal');
title('Ground Track unperturbed - 1 day')

figure
A = imread('1024px-Land_ocean_ice_2048.jpg');
image([-180 180],[90 -90],A);
set(gca,'YDir','normal')
hold on;
plot(lon_10d, lat_10d, 'g', 'LineWidth', 1);
plot(lon_10d(1), lat_10d(1), 'or', 'MarkerSize', 10, 'LineWidth', 4);
plot(lon_10d(end), lat_10d(end), 'xr', 'MarkerSize', 10, 'LineWidth', 4);
grid on
axis equal
xlim([-180 180]);
ylim([-90 90]);
xticks([-180 -150 -120 -90 -60 -30 0 30 60 90 120 150 180]);    % define x ticks
yticks([-90 -60 -30 0 30 60 90]);      % define y ticks
xlabel('Longitude [deg]');
ylabel('Latitude [deg]');
legend('Ground track','Initial point','Final point', 'Location', 'NorthOutside','Orientation','horizontal');
title('Ground Track unperturbed - 10 days')

%% repeated ground track

om_E = deg2rad(15.04)/3600;
m = 3;
var = 11;
kep_el(1) = a_required(om_E, m, var);
lon_green_i = 0;

[~, ~, lon1, lat1] = groundtrack(kep_el, lon_green_i, t_vect_1);
[~, ~, lon_1d, lat_1d] = groundtrack(kep_el, lon_green_i, t_vect_2);
[~, ~, lon_10d, lat_10d] = groundtrack(kep_el, lon_green_i, t_vect_3);

figure
A = imread('1024px-Land_ocean_ice_2048.jpg');
image([-180 180],[90 -90],A);
set(gca,'YDir','normal')
hold on;
plot(lon1, lat1, 'g', 'LineWidth', 1);
plot(lon1(1), lat1(1), 'or', 'MarkerSize', 10, 'LineWidth', 4);
plot(lon1(end), lat1(end), 'xr', 'MarkerSize', 10, 'LineWidth', 4);
grid on
axis equal
xlim([-180 180]);
ylim([-90 90]);
xticks([-180 -150 -120 -90 -60 -30 0 30 60 90 120 150 180]);    % define x ticks
yticks([-90 -60 -30 0 30 60 90]);      % define y ticks
xlabel('Longitude [deg]');
ylabel('Latitude [deg]');
legend('Ground track','Initial point','Final point', 'Location', 'NorthOutside','Orientation','horizontal');
title('Repeated Ground Track unperturbed - 1 orbit')

figure
A = imread('1024px-Land_ocean_ice_2048.jpg');
image([-180 180],[90 -90],A);
set(gca,'YDir','normal')
hold on;
plot(lon_1d, lat_1d, 'g', 'LineWidth', 1);
plot(lon_1d(1), lat_1d(1), 'or', 'MarkerSize', 10, 'LineWidth', 4);
plot(lon_1d(end), lat_1d(end), 'xr', 'MarkerSize', 10, 'LineWidth', 4);
grid on
axis equal
xlim([-180 180]);
ylim([-90 90]);
xticks([-180 -150 -120 -90 -60 -30 0 30 60 90 120 150 180]);    % define x ticks
yticks([-90 -60 -30 0 30 60 90]);      % define y ticks
xlabel('Longitude [deg]');
ylabel('Latitude [deg]');
legend('Ground track','Initial point','Final point', 'Location', 'NorthOutside','Orientation','horizontal');
title('Repeated Ground Track unperturbed - 1 day')

figure
A = imread('1024px-Land_ocean_ice_2048.jpg');
image([-180 180],[90 -90],A);
set(gca,'YDir','normal')
hold on;
plot(lon_10d, lat_10d, 'g', 'LineWidth', 1);
plot(lon_10d(1), lat_10d(1), 'or', 'MarkerSize', 10, 'LineWidth', 4);
plot(lon_10d(end), lat_10d(end), 'xr', 'MarkerSize', 10, 'LineWidth', 4);
grid on
axis equal
xlim([-180 180]);
ylim([-90 90]);
xticks([-180 -150 -120 -90 -60 -30 0 30 60 90 120 150 180]);    % define x ticks
yticks([-90 -60 -30 0 30 60 90]);      % define y ticks
xlabel('Longitude [deg]');
ylabel('Latitude [deg]');
legend('Ground track','Initial point','Final point', 'Location', 'NorthOutside','Orientation','horizontal');
title('Repeated Ground Track unperturbed - 10 days')

%% J2-Drag perturbed ground track

[~, ~, lon, lat] = groundtrack_pert(kep_el, lon_green_i, t_vect_3);
kep_el(1) = a_guess;
[~, ~, lon_norm_pert, lat_norm_pert] = groundtrack_pert(kep_el, lon_green_i, t_vect_3);


figure
A = imread('1024px-Land_ocean_ice_2048.jpg');
image([-180 180],[90 -90],A);
set(gca,'YDir','normal')
hold on;
plot(lon, lat, 'g', 'LineWidth', 1);
plot(lon(1), lat(1), 'or', 'MarkerSize', 10, 'LineWidth', 4);
plot(lon(end), lat(end), 'xr', 'MarkerSize', 10, 'LineWidth', 4);
grid on
axis equal
xlim([-180 180]);
ylim([-90 90]);
xticks([-180 -150 -120 -90 -60 -30 0 30 60 90 120 150 180]);    % define x ticks
yticks([-90 -60 -30 0 30 60 90]);      % define y ticks
xlabel('Longitude [deg]');
ylabel('Latitude [deg]');
legend('Ground track','Initial point','Final point', 'Location', 'NorthOutside','Orientation','horizontal');
title('Repeated Ground Track + Perturbation effect - 10 days')

figure
A = imread('1024px-Land_ocean_ice_2048.jpg');
image([-180 180],[90 -90],A);
set(gca,'YDir','normal')
hold on;
plot(lon_norm_pert, lat_norm_pert, 'g', 'LineWidth', 1);
plot(lon_norm_pert(1), lat_norm_pert(1), 'or', 'MarkerSize', 10, 'LineWidth', 4);
plot(lon_norm_pert(end), lat_norm_pert(end), 'xr', 'MarkerSize', 10, 'LineWidth', 4);
grid on
axis equal
xlim([-180 180]);
ylim([-90 90]);
xticks([-180 -150 -120 -90 -60 -30 0 30 60 90 120 150 180]);    % define x ticks
yticks([-90 -60 -30 0 30 60 90]);      % define y ticks
xlabel('Longitude [deg]');
ylabel('Latitude [deg]');
legend('Ground track','Initial point','Final point', 'Location', 'NorthOutside','Orientation','horizontal');
title('Nominal Ground Track + Perturbation effect - 10 days')

%% Orbit propagation - cartesian and keplerian elements

kep_el = [17766, 0.6236, deg2rad(19.5809), deg2rad(180), deg2rad(50), deg2rad(0)];
a0 = kep_el(1);
e0 = kep_el(2);
i0 = kep_el(3);
OM0 = kep_el(4);
om0 = kep_el(5);
f0 = kep_el(6);
t0 = 0;
state_vect=[a0;e0;i0;OM0;om0;f0];
T = 2*pi*sqrt(a0^3/muE);
time_year = 10*365*24*60*60;
n_orbits = ceil(time_year/T);
time=n_orbits*T;
points_per_orbit = 50;
N = points_per_orbit*n_orbits;
tspan = linspace( t0, time, N );
J2=astroConstants(9);
mu=astroConstants(13);
R=astroConstants(23);
options = odeset( 'RelTol', 1e-13, 'AbsTol', 1e-14 );
[ Time, STATES ] = ode113( @(t,state) gauss_orbit_propagation_eqmotion(t,state,mu,J2,R), tspan, state_vect, options );
[ ~, STATES2 ] = ode113( @(t,s) tbp_ode_pert(t,s,mu,J2,R), tspan, [r0; v0], options);

%%
STATES(:,3) = rad2deg(wrapTo2Pi(STATES(:,3)));
STATES(:,4) = rad2deg(wrapTo2Pi(STATES(:,4)));
STATES(:,5) = rad2deg(wrapTo2Pi(STATES(:,5)));
STATES(:,6) = rad2deg(wrapTo2Pi(STATES(:,6)));

% satellite position propagated for 1 year
rr = STATES2(:,1:3)';

% keplerian elements evolution from cartesian propagation
cart_to_kep_el = zeros(length(Time),6);
for var=1:length(Time)
    [aa,ee,ii,OMOM,omom,thth]=car2kep(STATES2(var,1:3)',STATES2(var,4:6)',mu);
    cart_to_kep_el(var,:) = [aa,ee,ii,OMOM,omom,thth];
end
cart_to_kep_el(:,3) = rad2deg(wrapTo2Pi(cart_to_kep_el(:,3)));
cart_to_kep_el(:,4) = rad2deg(wrapTo2Pi(cart_to_kep_el(:,4)));
cart_to_kep_el(:,5) = rad2deg(wrapTo2Pi(cart_to_kep_el(:,5)));
cart_to_kep_el(:,6) = rad2deg(wrapTo2Pi(cart_to_kep_el(:,6)));

%% filtering results
a_average = sum(STATES(:,1))/length(STATES(:,1));
T_average = 2*pi*sqrt(a_average^3/mu);
k = round((3*T_average)/(tspan(end)-tspan(1))*length(tspan));
a_filt = movmean(STATES(:,1),k,'Endpoints','shrink');
e_filt = movmean(STATES(:,2),k,'Endpoints','shrink');
i_filt = movmean(STATES(:,3),k,'Endpoints','shrink');
OM_filt = movmean(STATES(:,4),k,'Endpoints','shrink');
om_filt = movmean(STATES(:,5),k,'Endpoints','shrink');
f_filt = movmean(STATES(:,6),k,'Endpoints','shrink');

%% relative error between the two propagation methods
err_a = abs(STATES(:,1)-cart_to_kep_el(:,1))/(a0);
err_e = abs(STATES(:,2)-cart_to_kep_el(:,2));
err_i = abs(STATES(:,3)-cart_to_kep_el(:,3))/(2*pi);
err_OM = abs(STATES(:,4)-cart_to_kep_el(:,4))/(2*pi);
err_om = abs(STATES(:,5)-cart_to_kep_el(:,5))/(2*pi);
err_f = abs(deg2rad(STATES(:,6))-deg2rad(cart_to_kep_el(:,6)))./(deg2rad(STATES(:,6)));

%% Plotting propagation results - a
x_vect = linspace(0, n_orbits, N);

figure
t1 = tiledlayout(1,3);
nexttile
semilogy(x_vect, err_a, 'b');
xlabel('time [T]');
ylabel('|a_{Gauss}-a_{car}|/a_0');
title('Relative Error');
grid on
nexttile
plot(x_vect, cart_to_kep_el(:,1), 'b')
hold on
grid on
plot(x_vect, STATES(:,1), 'r')
plot(x_vect, a_filt, 'g', 'LineWidth', 2)
xlabel('time [T]');
ylabel('a [km]');
legend('Cartesian', 'Gauss', 'secular (filtered)');
title('10 years');
nexttile
plot(x_vect(1:10*points_per_orbit), cart_to_kep_el(1:10*points_per_orbit,1), 'b')
hold on
grid on
plot(x_vect(1:10*points_per_orbit), STATES(1:10*points_per_orbit,1), 'r')
plot(x_vect(1:10*points_per_orbit), a_filt(1:10*points_per_orbit), 'g', 'LineWidth', 2)
xlabel('time [T]');
ylabel('a [km]');
legend('Cartesian', 'Gauss', 'secular (filtered)');
title('10 orbits');
title(t1,'Orbit Propagation Results - Semi Major Axis')

%% Plotting propagation results - e

figure
t2 = tiledlayout(1,3);
nexttile
semilogy(x_vect, err_e, 'b');
xlabel('time [T]');
ylabel('|e_{Gauss}-e_{car}|');
title('Relative Error');
grid on
nexttile
plot(x_vect, cart_to_kep_el(:,2), 'b')
hold on
grid on
plot(x_vect, STATES(:,2), 'r')
plot(x_vect, e_filt, 'g', 'LineWidth', 2)
xlabel('time [T]');
ylabel('e');
legend('Cartesian', 'Gauss', 'secular (filtered)');
title('10 years');
nexttile
plot(x_vect(1:10*points_per_orbit), cart_to_kep_el(1:10*points_per_orbit,2), 'b')
hold on
grid on
plot(x_vect(1:10*points_per_orbit), STATES(1:10*points_per_orbit,2), 'r')
plot(x_vect(1:10*points_per_orbit), e_filt(1:10*points_per_orbit), 'g', 'LineWidth', 2)
xlabel('time [T]');
ylabel('e');
legend('Cartesian', 'Gauss', 'secular (filtered)');
title('10 orbits');
title(t2,'Orbit Propagation Results - Eccentricity');

%% Plotting propagation results - i

figure
t3 = tiledlayout(1,3);
nexttile
semilogy(x_vect, err_i, 'b');
xlabel('time [T]');
ylabel('|i_{Gauss}-i_{car}|/2\pi');
title('Relative Error');
grid on
nexttile
plot(x_vect, cart_to_kep_el(:,3), 'b')
hold on
grid on
plot(x_vect, STATES(:,3), 'r')
plot(x_vect, i_filt, 'g', 'LineWidth', 2)
xlabel('time [T]');
ylabel('i [deg]');
legend('Cartesian', 'Gauss', 'secular (filtered)');
title('10 years');
nexttile
plot(x_vect(1:10*points_per_orbit), cart_to_kep_el(1:10*points_per_orbit,3), 'b')
hold on
grid on
plot(x_vect(1:10*points_per_orbit), STATES(1:10*points_per_orbit,3), 'r')
plot(x_vect(1:10*points_per_orbit), i_filt(1:10*points_per_orbit), 'g', 'LineWidth', 2)
xlabel('time [T]');
ylabel('i [deg]');
legend('Cartesian', 'Gauss', 'secular (filtered)');
title('10 orbits');
title(t3,'Orbit Propagation Results - Inclination');

%% Plotting propagation results - OM

figure
t4 = tiledlayout(1,3);
nexttile
semilogy(x_vect, err_OM, 'b');
xlabel('time [T]');
ylabel('|\Omega_{Gauss}-\Omega_{car}|/2\pi');
title('Relative Error');
grid on
nexttile
plot(x_vect, cart_to_kep_el(:,4), 'b')
hold on
grid on
plot(x_vect, STATES(:,4), 'r')
plot(x_vect, OM_filt, 'g', 'LineWidth', 2)
xlabel('time [T]');
ylabel('\Omega [deg]');
legend('Cartesian', 'Gauss', 'secular (filtered)');
title('10 years');
nexttile
plot(x_vect(1:10*points_per_orbit), cart_to_kep_el(1:10*points_per_orbit,4), 'b')
hold on
grid on
plot(x_vect(1:10*points_per_orbit), STATES(1:10*points_per_orbit,4), 'r')
plot(x_vect(1:10*points_per_orbit), OM_filt(1:10*points_per_orbit), 'g', 'LineWidth', 2)
xlabel('time [T]');
ylabel('\Omega [deg]');
legend('Cartesian', 'Gauss', 'secular (filtered)');
title('10 orbits');
title(t4,'Orbit Propagation Results - RAAN');

%% Plotting propagation results - om

figure
t5 = tiledlayout(1,3);
nexttile
semilogy(x_vect, err_om, 'b');
xlabel('time [T]');
ylabel('|\omega_{Gauss}-\omega_{car}|/2\pi');
title('Relative Error');
grid on
nexttile
plot(x_vect, cart_to_kep_el(:,5), 'b')
hold on
grid on
plot(x_vect, STATES(:,5), 'r')
plot(x_vect, om_filt, 'g', 'LineWidth', 2)
xlabel('time [T]');
ylabel('\omega [deg]');
legend('Cartesian', 'Gauss', 'secular (filtered)');
title('10 years');
nexttile
plot(x_vect(1:10*points_per_orbit), cart_to_kep_el(1:10*points_per_orbit,5), 'b')
hold on
grid on
plot(x_vect(1:10*points_per_orbit), STATES(1:10*points_per_orbit,5), 'r')
plot(x_vect(1:10*points_per_orbit), om_filt(1:10*points_per_orbit), 'g', 'LineWidth', 2)
xlabel('time [T]');
ylabel('\omega [deg]');
legend('Cartesian', 'Gauss', 'secular (filtered)');
title('10 orbits');
title(t5,'Orbit Propagation Results - Argument of Pericenter');

%% Plotting propagation results - f

figure
t6 = tiledlayout(1,3);
nexttile
semilogy(x_vect, err_f, 'b');
xlabel('time [T]');
ylabel('|f_{Gauss}-f_{car}|/|f_{Gauss}|');
title('Relative Error');
grid on
nexttile
plot(x_vect, cart_to_kep_el(:,6), 'b')
hold on
grid on
plot(x_vect, STATES(:,6), 'r')
plot(x_vect, f_filt, 'g', 'LineWidth', 2)
xlabel('time [T]');
ylabel('f [deg]');
legend('Cartesian', 'Gauss', 'secular (filtered)');
title('10 years');
nexttile
plot(x_vect(1:10*points_per_orbit), cart_to_kep_el(1:10*points_per_orbit,6), 'b')
hold on
grid on
plot(x_vect(1:10*points_per_orbit), STATES(1:10*points_per_orbit,6), 'r')
plot(x_vect(1:10*points_per_orbit), f_filt(1:10*points_per_orbit), 'g', 'LineWidth', 2)
xlabel('time [T]');
ylabel('f [deg]');
legend('Cartesian', 'Gauss', 'secular (filtered)');
title('10 orbits');
title(t6,'Orbit Propagation Results - True Anomaly');

%%
PAR = 2000;
X = [];
for i = 1:n_orbits/PAR
    X = [X, rr( 1,((N/n_orbits)*(PAR*i-1)+1):((N/n_orbits)*PAR*i) )];
    X = [X,NaN];
end

Y = [];
for i = 1:n_orbits/PAR
    Y = [Y, rr( 2,((N/n_orbits)*(PAR*i-1)+1):((N/n_orbits)*PAR*i) )];
    Y = [Y,NaN];
end

Z = [];
for i = 1:n_orbits/PAR
    Z = [Z, rr( 3,((N/n_orbits)*(PAR*i-1)+1):((N/n_orbits)*PAR*i) )];
    Z = [Z,NaN];
end

color = [];
for i=1:n_orbits/PAR
    color = [color, PAR*i*ones(1,(N/n_orbits))];
    color = [color,NaN];
end

figure
patch(X,Y,Z,color,'FaceColor','none', 'EdgeColor', 'flat','LineWidth',2)
view(3)
hold on
axis equal
earth_example
xlabel("x [km]");
ylabel("y [km]");
zlabel("z [km]");
colorbar
h = colorbar;
title(h, 'N_{orbit}');
grid on
title('Orbit evolution over 10 years');

%% Comparison with real data
real_data = readTLE(fullfile(root, 'data', 'data_10.txt'));   % TLE history of NORAD 39371, see data/README.md
kep_el = real_data(1,:);
a0 = kep_el(1);
e0 = kep_el(2);
i0 = kep_el(3);
OM0 = kep_el(4);
om0 = kep_el(5);
f0 = kep_el(6);
t0 = 0;
state_vect=[a0;e0;i0;OM0;om0;f0];
[r0,v0] = kep2car(kep_el(1),kep_el(2),kep_el(3),kep_el(4),kep_el(5),kep_el(6),muE);
T = 2*pi*sqrt(a0^3/muE);
time = 10*365*24*60*60;
tspan = linspace( t0, time, length(real_data(:,1)) );
options = odeset( 'RelTol', 1e-13, 'AbsTol', 1e-14 );
[ Time, STATES3 ] = ode113( @(t,state) gauss_orbit_propagation_eqmotion(t,state,muE,J2,R), tspan, state_vect, options );
[ Time2, STATES4 ] = ode113( @(t,s) tbp_ode_pert(t,s,muE,J2,R), tspan, [r0; v0], options);

%%
x_vect = linspace(0,1,length(real_data(:,1)));
figure
plot(x_vect, real_data(:,1), 'r')
hold on
grid on
plot(x_vect, STATES3(:,1), 'b')
title('Comparison with real data - Semi major axis');
xlabel('time [year]');
ylabel('a [km]');
legend('Real data', 'Gauss propagation');
%%
x_vect = linspace(0,1,length(real_data(:,1)));
figure
plot(x_vect, real_data(:,2), 'r')
hold on
grid on
plot(x_vect, STATES3(:,2), 'b')
title('Comparison with real data - Eccentricity');
xlabel('time [year]');
ylabel('e [-]');
legend('Real data', 'Gauss propagation');
%%
x_vect = linspace(0,1,length(real_data(:,1)));
figure
plot(x_vect, real_data(:,3), 'r')
hold on
grid on
plot(x_vect, STATES3(:,3), 'b')
title('Comparison with real data - Inclination');
xlabel('time [year]');
ylabel('i [rad]');
legend('Real data', 'Gauss propagation');
