function kep = readTLE(file)
% READTLE: reads (TLE) file.
%
% INPUTS:
%   file    - Path to any standard two-line element file.
% 
% Outputs:
%   kep: keplerian elements matrix
%       a: semi-major axis                         [km]
%       e: eccentricity                            [-]
%       i: inclination                             [rad]
%       OM: RAANS                                  [rad]
%       om: argument of pericenter                 [rad]
%       th: true anomaly                           [rad]
%
% CONTRIBUTORS:
%   Emanuele Tomassi
%   Alessio Prosperi
%--------------------------------------------------------------------------


  fd = fopen(file,'r');
  if fd < 0, fd = fopen([file '.txt'],'r'); end
  assert(fd > 0,['Can''t open file ' file ' for reading.'])
  kep = [];
  EpochY = [];
  EpochD = [];

  q = 0;
  A1 = fgetl(fd);
  A2 = fgetl(fd);

  while ischar(A2)

    q = q + 1;

    %Epoch
    EpochYY = str2num(A1(19:20));
    EpochY = [EpochY; EpochYY];
    EpochDD = str2num(A1(21:32));
    EpochD = [EpochD; EpochDD];

    %Inclination
    i = deg2rad(str2num(A2(9:16)));

    % RAANS
    OM = deg2rad(str2num(A2(18:25)));

    %Eccentricity
    e = str2num(['.' A2(27:33)]);

    %Argument of perigee
    om = deg2rad(str2num(A2(35:42)));

    %Mean Anomaly
    M = deg2rad(str2num(A2(44:51)));

    %Mean motion
    n = str2num(A2(53:63));

    %Semi-major axis
    T = 86400/n;
    a = ((T/(2*pi))^2*398.6e12)^(1/3)*1e-3;

    %True Anomaly
    options = optimset('Display','off', 'TolFun', 1e-13);
    fun = @(E) E -e*sin(E) -M;     % Kepler's equation
    E = fzero(fun,pi,options);
    th = 2*atan(sqrt((1+e)/(1-e))*tan(E/2));
    th = wrapTo2Pi(th);
      
    kepp = [a, e, i, OM, om, th];
    kep = [kep; kepp];

    A1 = fgetl(fd);
    A2 = fgetl(fd);
  end

  fclose(fd);

end
