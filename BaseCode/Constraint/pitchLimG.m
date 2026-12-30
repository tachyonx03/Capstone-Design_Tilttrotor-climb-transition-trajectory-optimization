function [up, down] = pitchLimG(p)

up = p.ctrl.maxPitch;   down = up;
if isfield(p.ctrl, 'maxPitchUp'),   up   = p.ctrl.maxPitchUp;   end
if isfield(p.ctrl, 'maxPitchDown'), down = p.ctrl.maxPitchDown; end
end
