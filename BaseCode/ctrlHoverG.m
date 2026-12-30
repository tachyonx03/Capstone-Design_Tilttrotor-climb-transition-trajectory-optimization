function [wz, wtheta, sNext, dbg] = ctrlHoverG(s, x, hRef, p)
%CTRLHOVERG  One 200 Hz tick of the stock multicopter longitudinal controller.
%
%   [wz, wtheta, sNext, dbg] = CTRLHOVERG(s, x, hRef, p) reproduces the
%   longitudinal part of VTOLTiltrotor/Autopilot/Multicopter Controller.
%
%   Inputs
%       s     derivative-filter state of the vertical-rate PID (scalar)
%       x     plant state [ub; wb; q; theta; h; xe]
%       hRef  commanded altitude [m], positive up
%       p     parameter struct from vtolParamsCap
%
%   Outputs
%       wz      rotor-speed increment demanded by the altitude loop  [rev/s]
%       wtheta  rotor-speed increment demanded by the pitch loop     [rev/s]
%       sNext   filter state one tick later
%
%   Structure, read off the model on 2026-08-23:
%
%       Altitude   e_z  = zRef - z              PID Controller  (form = P)
%                  vzCmd = P_Z*e_z - D_Z*vz     Sum3 / Sum2
%                  e_vz = vzCmd - vz            Sum1
%                  wz   = PID(e_vz)             PID Controller1 (P, D, N; I = 0)
%
%       Pitch      e_th = 0 - theta             Ref Attitude is a constant 0
%                  qCmd = P_PITCH*e_th - D_PITCH*q
%                  e_q  = qCmd - q
%                  wtheta = P_PITCH_RATE*e_q    (form = PID but I = D = 0)
%
%   Two things matter and are easy to get wrong:
%     1. The model works in NED, so z = -h and vz = -hdot. That is why P_Z and
%        D_Z are negative in controlParams.
%     2. There is NO integrator anywhere in this chain. I_VZ = 1.4 exists in the
%        parameter struct but no block references it; the wired gain is I_Z = 0.
%        Steady-state altitude error is still ~zero because w_trim alone already
%        balances the weight.
%
%   See also VTOLPARAMSCAP, VTOLPLANT3DOFG, CTRLSCHEDULER.

q     = x(3);
theta = x(4);
h     = x(5);

% Earth-frame vertical states in the model's own sign convention (down positive)
hDot = x(1)*sin(theta) - x(2)*cos(theta);
z    = -h;
vz   = -hDot;
zRef = -hRef;

%% ---- Altitude cascade -------------------------------------------------
eZ    = zRef - z;
vzCmd = p.ctrl.P_Z*eZ - p.ctrl.D_Z*vz;
eVz   = vzCmd - vz;

% Filtered derivative, parallel form:  D*N*s/(s+N) = D*N*(e - sFilt),
% with sFilt the output of the first-order filter N/(s+N).
dTerm = p.ctrl.D_VZ * p.ctrl.N_VZ * (eVz - s);
wz    = p.ctrl.P_VZ*eVz + dTerm;

% Forward Euler at the controller rate, matching the stock PID block setting.
sNext = s + p.ctrl.Ts * p.ctrl.N_VZ * (eVz - s);

%% ---- Pitch cascade ----------------------------------------------------
eTheta = p.ctrl.thetaRef - theta;
qCmd   = p.ctrl.P_PITCH*eTheta - p.ctrl.D_PITCH*q;
eQ     = qCmd - q;
wtheta = p.ctrl.P_PITCH_RATE*eQ;

if nargout > 3
    dbg = struct('z',z, 'vz',vz, 'zRef',zRef, 'eZ',eZ, 'vzCmd',vzCmd, ...
                 'eVz',eVz, 'dTerm',dTerm, 'eTheta',eTheta, 'qCmd',qCmd, 'eQ',eQ);
end
end
