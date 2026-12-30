function [stop, why] = stopCheckG(logFile, fvals, cviol, stallN)
%STOPCHECKG  Should fmincon stop now, with the current iterate kept?
%   (2026-10-09, called from the optimisers' OutputFcn LOGPROGRESS)
%
%   [stop, why] = STOPCHECKG(logFile, fvals, cviol, stallN)
%       logFile  the solve's log; its folder is where a STOP file is looked for
%       fvals    objective values of the iterations so far
%       cviol    constraint violation of the current iterate
%       stallN   0 = no stall test; N = stop when the last N objective values
%                differ by at most 1e-6 x |f| while cviol <= 1e-7
%
%   WHY.  fmincon hands back the current iterate, exit flag -1, when the output
%   function returns stop = true (MathWorks: output functions), so the caller
%   saves and judges it as usual.  A cancelled parfeval loses the whole pass.
%     STOP file   a user stop.  The file is renamed STOP_used_<time> so the
%                 next pass / step in the same folder runs normally.
%     stall       the run sits on a solution but does not meet fmincon's own
%                 stopping test (2026-10-09: back transition 134 -> 300
%                 iterations at the same objective, -0.498472, step 3e-6).
%   The runner accepts exit flag -1 like the iteration cap: only if the
%   iterate is feasible (RUN_PLANEXECUTIONREFINEG).
stop = false;   why = '';
if isempty(logFile), return, end
d = fileparts(logFile);
while isfile(fullfile(d, 'PAUSE'))   % PAUSE 파일 = 그 자리에서 쉼 (지운 뒤 다음 반복부터 그대로 이어감)
    pause(30);
end
f = fullfile(d, 'STOP');
if isfile(f)
    stop = true;   why = 'STOP file';
    movefile(f, fullfile(d, ['STOP_used_' char(datetime('now', 'Format', 'HHmmss'))]));
    return
end
if stallN > 0 && numel(fvals) >= stallN && cviol <= 1e-7
    w  = fvals(end-stallN+1:end);
    ch = (max(w) - min(w)) / max(1, abs(w(end)));
    if ch <= 1e-6
        stop = true;
        why  = sprintf('stall: last %d iterations, relative change %.2g', stallN, ch);
    end
end
end
