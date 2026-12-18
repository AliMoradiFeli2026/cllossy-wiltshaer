%% Relative motion (Clohessy-Wiltshire in LVLH) with differential J2 and lunar perturbation
% State z = [dr(3); dv(3); R(3); V(3)]
%   dr, dv : chaser relative to target, LVLH frame (x radial, y along-track, z cross-track), km, km/s
%   R, V   : target, inertial frame, km, km/s
clear
clc
close all

mu    = 398600;            % km^3/s^2
RE    = 6378;              % km
a     = RE + 422;          % ISS orbit radius, km
e     = 0;                 % eccentricity
inc   = 51.64*pi/180;      % inclination
w     = 64.213*pi/180;     % argument of periapsis
Omega = 9.314*pi/180;      % RAAN
th    = 0;                 % true anomaly

Tper = 2*pi/sqrt(mu)*a^1.5;   % orbital period, s
n    = 2*pi/Tper;             % mean motion, rad/s

dr0 = [-1; 0; 0];             % km
dv0 = [0; 2*n; 0];            % km/s, bounded (drift-free) condition: ydot0 = -2*n*x0
% If you really want an unbounded case, change dv0, e.g. dv0 = [0; 0.002; 0];

t0    = 0;
tspan = 10*Tper;

[R0,V0] = OP(a,e,inc,w,Omega,th);   % target initial state (columns)

y0 = [dr0; dv0; R0; V0];

options = odeset('RelTol',1e-9,'AbsTol',1e-10);
[t,z] = ode45(@Eq,[t0 tspan],y0,options);

%% Plots
labels = {'x (km)','y (km)','z (km)','v_x (km/s)','v_y (km/s)','v_z (km/s)'};
titles = {'Radial displacement x','Along-track displacement y','Cross-track displacement z', ...
          'Radial velocity v_x','Along-track velocity v_y','Cross-track velocity v_z'};
for k = 1:6
    figure(k)
    plot(t/3600, z(:,k)); grid on
    xlabel('Time (h)');
    ylabel(labels{k});
    title(titles{k});
end

figure(7)
plot(z(:,2), z(:,1)); grid on; axis equal
xlabel('y, along-track (km)');
ylabel('x, radial (km)');
title('Relative trajectory (LVLH)');

%% ---------------------------------------------------------------- functions
function dydt = Eq(t,z)
% Relative equations of motion (linearised, circular reference orbit)
% plus differential J2 and third-body (Moon) perturbations.
mu = 398600;

dr = z(1:3);   dv = z(4:6);     % relative state, LVLH
R  = z(7:9);   V  = z(10:12);   % target, inertial
r  = norm(R);
H  = cross(R,V);  h = norm(H);

% Inertial -> LVLH rotation using argument of latitude u (no singularity at e = 0)
N   = cross([0;0;1],H);  nN = norm(N);
inc = acos(H(3)/h);
Om  = atan2(N(2),N(1));
u   = atan2(dot(R,cross(H/h,N/nN)), dot(R,N/nN));
R3  = @(x)[cos(x) sin(x) 0; -sin(x) cos(x) 0; 0 0 1];
R1  = @(x)[1 0 0; 0 cos(x) sin(x); 0 -sin(x) cos(x)];
T   = R3(u)*R1(inc)*R3(Om);          % inertial -> LVLH

% Perturbations: differential between chaser and target, computed in inertial frame
Rc  = R + T'*dr;                     % chaser position, inertial
apt = J2acc(R)  + atb(t,R);          % target
apc = J2acc(Rc) + atb(t,Rc);         % chaser
da  = T*(apc - apt);                 % differential, in LVLH

dax =  (2*mu/r^3 + h^2/r^4)*dr(1) + 2*h/r^2*dv(2) + da(1);
day = -(mu/r^3 - h^2/r^4)*dr(2)   - 2*h/r^2*dv(1) + da(2);
daz = -mu/r^3*dr(3) + da(3);

dV   = -mu*R/r^3 + J2acc(R) + atb(t,R);   % perturbed target
dydt = [dv; dax; day; daz; V; dV];
end

function [r_N,v_N] = OP(a,e,i,w,Omega,th)
% Orbital elements -> inertial position and velocity (column vectors)
mu = 398600;
h  = sqrt(mu*a*(1-e^2));

rp = h^2/mu/(1+e*cos(th))*[cos(th); sin(th); 0];
vp = mu/h*[-sin(th); e+cos(th); 0];
T1_i     = [1 0 0; 0 cos(i) sin(i); 0 -sin(i) cos(i)];
T3_w     = [cos(w) sin(w) 0; -sin(w) cos(w) 0; 0 0 1];
T3_Omega = [cos(Omega) sin(Omega) 0; -sin(Omega) cos(Omega) 0; 0 0 1];
T_IP = T3_w*T1_i*T3_Omega;
T_PI = T_IP';
r_N = T_PI*rp;
v_N = T_PI*vp;
end

function a = atb(t,x)
% Third-body (Moon) perturbing acceleration, inertial frame
rm  = 384400;          % km
wm  = 2.5972e-06;      % rad/s
mum = 4903.02;         % km^3/s^2
im  = 28.5*pi/180;
rmoon = rm*[cos(wm*t); sin(wm*t)*cos(im); sin(wm*t)*sin(im)];
a = mum*((rmoon - x)/norm(rmoon - x)^3 - rmoon/norm(rmoon)^3);
end

function a = J2acc(x)
% J2 perturbing acceleration, inertial frame
mu  = 398600;
RE  = 6378;
J2c = 1082.63e-6;
r = norm(x);
f = 1 - 5*x(3)^2/r^2;
a = -1.5*J2c*mu*RE^2/r^4 * [f*x(1)/r; f*x(2)/r; (f+2)*x(3)/r];
end