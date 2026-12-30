function ix = sigIndexG()
%SIGINDEXG  The one place that says which slot in a vector is which signal.
%
%   ix = SIGINDEXG() returns an index map so that code can write
%   u(ix.u.tilt) instead of u(3).  Nothing here changes any existing vector:
%   every order below is read off the code that is already running.
%
%   WHY THIS EXISTS (2026-09-21)
%   Four different orders were in use at the same time:
%
%       optimiser actuator state   z = [tilt, nF, nR, de]            4 slots
%       run-loop actuator state    z = [tiltRL, tilt, nF, nR, de]    5 slots
%       command everywhere in code u = [nF, nR, tilt, de]            4 slots
%       guidance interface doc     c = [tilt, nF, nR, de]            4 slots
%
%   The doc order and the code order put TILT and FRONT ROTOR in swapped
%   slots.  Hand a plan built on the doc order to code built on the code
%   order and a 90 deg tilt command arrives as a 90 rev/s rotor command.
%   Nothing catches that: both are plain numbers in range.
%
%   THE CODE ORDER IS THE ONE THAT COUNTS.  It comes from the stock model and
%   is baked into VTOLLIMITSG, VTOLPLANT3DOFG, RUNSIM3DOFG and
%   OPTTRANSITIONG.  The documents are what gets corrected.
%
%   FIELDS
%       ix.x      airframe state     u w q theta h xe
%       ix.zOpt   actuator state as the optimiser carries it       (4)
%       ix.zRun   actuator state as the run loop carries it        (5)
%       ix.u      command vector                                   (4)
%       ix.uAct   what reaches the airframe - same order as ix.u   (4)
%       ix.names  the same information as cell lists, for printing
%       ix.pack   @(s, which) named struct -> column vector
%       ix.unpack @(v, which) column vector -> named struct
%
%   UNITS  rotor speeds rev/s, angles rad, speeds m/s, altitude m.
%
%   THE TWO TILT SLOTS IN ZRUN ARE NOT A TYPO.  The run loop carries the tilt
%   command after rate limiting (tiltRL) and the tilt after the servo lag
%   (tilt) as separate states; the optimiser models the tilt with a single
%   lag and imposes the rate limit on the commands instead.  zOpt.tilt lines
%   up with zRun.tilt, not with zRun.tiltRL.
%
%   EXAMPLE
%       ix = sigIndexG();
%       c  = ix.pack(struct('nF',110,'nR',0,'tilt',pi/2,'de',-0.05), 'u');
%
%   See also VTOLLIMITSG, VTOLPLANT3DOFG, RUNSIM3DOFG.

names = struct( ...
    'x',    {{'u', 'w', 'q', 'theta', 'h', 'xe'}}, ...
    'zOpt', {{'tilt', 'nF', 'nR', 'de'}}, ...
    'zRun', {{'tiltRL', 'tilt', 'nF', 'nR', 'de'}}, ...
    'u',    {{'nF', 'nR', 'tilt', 'de'}});
names.uAct = names.u;

grp = fieldnames(names);
for k = 1:numel(grp)
    lst = names.(grp{k});
    for j = 1:numel(lst)
        ix.(grp{k}).(lst{j}) = j;
    end
end

ix.names  = names;
ix.pack   = @(s, which) packVec(s, names.(which), which);
ix.unpack = @(v, which) unpackVec(v, names.(which), which);
end

%% ------------------------------------------------------------------------
function v = packVec(s, lst, which)
%PACKVEC  Named struct -> column vector.  Missing field is an error, not a
%   silent zero: a zero rotor command and a forgotten rotor command look the
%   same in the log but not in the air.
v = zeros(numel(lst), 1);
for k = 1:numel(lst)
    if ~isfield(s, lst{k})
        error('sigIndexG:missingField', ...
              'field "%s" missing for group "%s"', lst{k}, which);
    end
    v(k) = s.(lst{k});
end
extra = setdiff(fieldnames(s), lst);
if ~isempty(extra)
    error('sigIndexG:extraField', ...
          'field "%s" is not part of group "%s"', extra{1}, which);
end
end

%% ------------------------------------------------------------------------
function s = unpackVec(v, lst, which)
%UNPACKVEC  Column vector -> named struct.
if numel(v) ~= numel(lst)
    error('sigIndexG:wrongLength', ...
          'group "%s" needs %d entries, got %d', which, numel(lst), numel(v));
end
for k = 1:numel(lst)
    s.(lst{k}) = v(k);
end
end
