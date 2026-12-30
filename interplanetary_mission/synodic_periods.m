%--------------------------------------------------------------------------
%
% This script has the purpouse to find the synodic period between Mercury,
% Earth and Neptune, with an acceptable approximation.
%
% CONTRIBUTORS:
% Alberto Grazzi
% Giordano Grillo
%
%--------------------------------------------------------------------------
%% Find best synodic period
clear
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'functions'), fullfile(root, '..', 'course_toolbox'));

close all
clc

% initial values definition
AU=astroConstants(2); % [km] mean distance Earth-Sun
mu_S=astroConstants(4); % [km^3/s^2] Sun planetary constant
mu_Me=astroConstants(11); % [km^3/s^2] Mercury planetary constant
mu_E=astroConstants(13); % [km^3/s^2] Earth planetary constant
mu_N=astroConstants(18); % [km^3/s^2] Neptune planetary constant

ibody_Me=1; % Mercury identification number
ibody_E=3; % Earth identification number
ibody_N=8; % Neptune identification number

Init_date=date2mjd2000([2029, 02, 01, 00, 00, 00]); %[days]
Fin_date=date2mjd2000([2069, 02, 01, 00, 00, 00]); %[days]

% initial positions of planets
kep_Me_init=uplanet(Init_date, ibody_Me);
[r_Me_init,~]=kep2car(kep_Me_init(1),kep_Me_init(2),kep_Me_init(3),kep_Me_init(4),kep_Me_init(5),kep_Me_init(6),mu_S);

kep_E_init=uplanet(Init_date, ibody_E);
[r_E_init,~]=kep2car(kep_E_init(1),kep_E_init(2),kep_E_init(3),kep_E_init(4),kep_E_init(5),kep_E_init(6),mu_S);

kep_N_init=uplanet(Init_date, ibody_N);
[r_N_init,~]=kep2car(kep_N_init(1),kep_N_init(2),kep_N_init(3),kep_N_init(4),kep_N_init(5),kep_N_init(6),mu_S);

ang_Me_and_E_init=acos(dot(r_Me_init,r_E_init)/(norm(r_Me_init)*norm(r_E_init)));
ang_E_and_N_init=acos(dot(r_E_init,r_N_init)/(norm(r_E_init)*norm(r_N_init)));
ang_Me_and_N_init=acos(dot(r_Me_init,r_N_init)/(norm(r_Me_init)*norm(r_N_init)));

%The starting point of this reasoning is evaluating the times in which
%Mercury and Earth are aligned, as well as Earth and Neptune are. To do this,
%we compute the ratio between the synodic period of Neptune wrt Earth, and
%the one of Mercury wrt Earth. Being that we obtain a real non integer
%number, from a practical point of view this number doesn't yield any
%significance. However, we can use this result to find its first integer
%multiple, that comes from multiplying it by 6. This gives us what is
%here called "encounter_times_int", approximately equal to 19. This number
%represents the number of times that Mercury and the Earth go back in the
%same relative position, when also Neptune and Earth go back to their same relative position.
%This condition gives us a global result of having the same relative position (which is
%also about the same absolute position wrt inital conditions) for all three
%planets. The number of days that have to pass before being in this
%condition can be computed as the synodic period of Neptune times 6, or
%analogously with the synodic period of Mercury times 19.

syn_Me=115.88;
syn_N=367.49;
encounter_times_real=syn_N/syn_Me;
encounter_times_int=encounter_times_real*6;
syn_tot_int=syn_N*6;                    

% final positions of planets
kep_Me_fin=uplanet(Init_date+syn_tot_int, ibody_Me);
[r_Me_fin,~]=kep2car(kep_Me_fin(1),kep_Me_fin(2),kep_Me_fin(3),kep_Me_fin(4),kep_Me_fin(5),kep_Me_fin(6),mu_S);

kep_E_fin=uplanet(Init_date+syn_tot_int, ibody_E);
[r_E_fin,~]=kep2car(kep_E_fin(1),kep_E_fin(2),kep_E_fin(3),kep_E_fin(4),kep_E_fin(5),kep_E_fin(6),mu_S);

kep_N_fin=uplanet(Init_date+syn_tot_int, ibody_N);
[r_N_fin,~]=kep2car(kep_N_fin(1),kep_N_fin(2),kep_N_fin(3),kep_N_fin(4),kep_N_fin(5),kep_N_fin(6),mu_S);

ang_Me_and_E_fin=acos(dot(r_Me_fin,r_E_fin)/(norm(r_Me_fin)*norm(r_E_fin)));
ang_E_and_N_fin=acos(dot(r_E_fin,r_N_fin)/(norm(r_E_fin)*norm(r_N_fin)));
ang_Me_and_N_fin=acos(dot(r_Me_fin,r_N_fin)/(norm(r_Me_fin)*norm(r_N_fin)));

figure()
hold on
plot3(0,0,0,'.y','markersize',15)
plot3(r_Me_init(1,:),r_Me_init(2,:),r_Me_init(3,:),'.r','markersize',20)
plot3(r_E_init(1,:),r_E_init(2,:),r_E_init(3,:),'.g','markersize',20)
plot3(r_N_init(1,:)/10,r_N_init(2,:)/10,r_N_init(3,:)/10,'.k','markersize',20)
plot3(r_Me_fin(1,:),r_Me_fin(2,:),r_Me_fin(3,:),'*r','markersize',20)
plot3(r_E_fin(1,:),r_E_fin(2,:),r_E_fin(3,:),'*g','markersize',20)
plot3(r_N_fin(1,:)/10,r_N_fin(2,:)/10,r_N_fin(3,:)/10,'*k','markersize',20)
grid on
axis equal

Delta_Me_E=rad2deg(ang_Me_and_E_fin-ang_Me_and_E_init);
Delta_E_N=rad2deg(ang_E_and_N_fin-ang_E_and_N_init);
Delta_Me_N=rad2deg(ang_Me_and_N_fin-ang_Me_and_N_init);









