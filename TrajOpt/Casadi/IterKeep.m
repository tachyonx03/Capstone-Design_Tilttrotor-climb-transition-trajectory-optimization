classdef IterKeep < casadi.Callback
%ITERKEEP  IPOPT 반복마다 불려 좋은 해를 보관함 (IPOPT_SOLVER 의 iteration_callback).
%   best   허용 오차 안에서 목적이 가장 작은 점      (.x .f .viol .iter)
%   least  제약 오차가 가장 작은 점
%   last   마지막으로 받은 점
%   기록 파일이 있으면 반복마다 한 줄 쓰고, STOP 파일 · 정체 검사 (STOPCHECKG) 로 멈춤
    properties
        lbx;   ubx;   lbg;   ubg
        tol;   logFile;   stallStop
        best  = struct('x', [], 'f', Inf, 'viol', Inf, 'iter', NaN)
        least = struct('x', [], 'f', Inf, 'viol', Inf, 'iter', NaN)
        last  = struct('x', [], 'f', Inf, 'viol', Inf, 'iter', NaN)
        fHist = zeros(1, 0)
        nCall = 0;   nSkip = 0;   why = ''
    end
    methods
        function self = IterKeep(lbx, ubx, lbg, ubg, tol, logFile, stallStop)
            self@casadi.Callback();
            self.lbx = lbx(:);   self.ubx = ubx(:);   self.lbg = lbg(:);   self.ubg = ubg(:);
            self.tol = tol;   self.logFile = logFile;   self.stallStop = stallStop;
            construct(self, 'iterKeep');
        end
        function n = get_n_in(~),  n = casadi.nlpsol_n_out(); end
        function n = get_n_out(~), n = 1; end
        function s = get_name_in(~, i),  s = casadi.nlpsol_out(i); end
        function s = get_name_out(~, ~), s = 'ret'; end
        function sp = get_sparsity_in(self, i)
            switch casadi.nlpsol_out(i)
                case 'f',            sp = casadi.Sparsity.dense(1, 1);
                case {'x', 'lam_x'}, sp = casadi.Sparsity.dense(numel(self.lbx), 1);
                case {'g', 'lam_g'}, sp = casadi.Sparsity.dense(numel(self.lbg), 1);
                otherwise,           sp = casadi.Sparsity(0, 0);
            end
        end
        function v = violation(self, x, g)
            v = max([0; self.lbx - x; x - self.ubx; self.lbg - g; g - self.ubg], [], 'includenan');
        end
        function out = eval(self, arg)
            out = {0};
            it = self.nCall;   self.nCall = it + 1;
            x = full(arg{1});   f = full(arg{2});   g = full(arg{3});
            if ~any(x) || ~all(isfinite([x; f; g]))          % 복구 단계 : 변수가 0 으로 옴 -> 버림
                self.nSkip = self.nSkip + 1;
                viol = NaN;
            else
                viol = self.violation(x, g);
                pt = struct('x', x, 'f', f, 'viol', viol, 'iter', it);
                self.last = pt;   self.fHist(end+1) = f;
                if viol < self.least.viol, self.least = pt; end
                if viol <= self.tol && f < self.best.f, self.best = pt; end
            end
            if isempty(self.logFile), return, end
            self.note(sprintf('%6d %12.6g %14.4e', it, f, viol));
            [stop, reason] = stopCheckG(self.logFile, self.fHist, viol, self.stallStop);
            if stop
                out = {1};   self.why = reason;
                self.note(sprintf('stop %s (%s)', char(datetime('now', 'Format', 'HH:mm:ss')), reason));
            end
        end
        function note(self, txt)
            if isempty(self.logFile), return, end
            fid = fopen(self.logFile, 'a');
            if fid > 0, fprintf(fid, '%s\n', txt);   fclose(fid); end
        end
    end
end
