function retiredCheckG(prob)
%RETIREDCHECKG  Refuse settings of features retired on 2026-11-01 (TrajOpt).
%   The restructuring kept only what the current plans use, so everything it
%   carries is covered by the regression tests.  Asking for a retired feature
%   is an error, never silently ignored.  The old optimisers are in Backup\
%   if one is ever needed again.
%     freeT            free final time (its time variable never reached the
%                      dynamics: the feature was already broken)
%     minAz, maxMargin minimum peak vertical acceleration / one shared margin
%                      (superseded by the per-item limitMargin, 2026-10-08)
%     azMax, jerkMax, rideFactor, wAz, wPitch, wJerk
%                      ride comfort, constraints and objective (user 11-01:
%                      "승차감 관련 제약 목적은 아예 폐기")
%     guess = 'line'   straight-line guess
%     guess = 'trimSpeed'  the back file's guess without a landing segment
%     trace            per-iteration tilt trace
%     interiorStart    pushing the start strictly inside the bounds
%     spline           time-knot B-spline + node pins (2026-11-06, map curve now)
%     speedTilt        속력-틸트 직선 근사 줄 (속력 - 틸트 표로 대체)
%     tiltRamp         역천이 틸트 시간 램프 고정 (속력 - 틸트 표로 대체)
%   고정된 것 (옵션 없앰, 고정값과 다른 값을 주면 에러) :
%     tiltTable = true (틸트 표 항상), tiltTabKind = 'bspline', tiltTabSpeed = 'horizontal',
%     curveMerge = false (곡선 3 조각)
%   Not checked: marginPitch (back file) only ever acted together with
%   maxMargin, so with maxMargin refused it has no effect left.
bad = {};
flag = @(f) isfield(prob, f) && ~isempty(prob.(f)) && any(logical(prob.(f)));
for f = {'freeT', 'minAz', 'maxMargin', 'trace', 'interiorStart'}
    if flag(f{1}), bad{end+1} = f{1}; end %#ok<AGROW>
end
for f = {'wAz', 'wPitch', 'wJerk'}
    if isfield(prob, f{1}) && ~isempty(prob.(f{1})) && prob.(f{1}) > 0, bad{end+1} = f{1}; end %#ok<AGROW>
end
for f = {'azMax', 'jerkMax'}
    if isfield(prob, f{1}) && ~isempty(prob.(f{1})), bad{end+1} = f{1}; end %#ok<AGROW>
end
if isfield(prob, 'rideFactor') && ~isempty(prob.rideFactor) && prob.rideFactor ~= 1
    bad{end+1} = 'rideFactor';
end
if isfield(prob, 'guess') && ischar(prob.guess) && any(strcmp(prob.guess, {'line', 'trimSpeed'}))
    bad{end+1} = ['guess = ' prob.guess];
end
if isfield(prob, 'spline') && isstruct(prob.spline) && isfield(prob.spline, 'on') && any(prob.spline.on)
    bad{end+1} = 'spline';
end
for f = {'speedTilt', 'tiltRamp'}
    if isfield(prob, f{1}) && ~isempty(prob.(f{1})), bad{end+1} = f{1}; end %#ok<AGROW>
end
fixed = {'tiltTable', true; 'tiltTabKind', 'bspline'; 'tiltTabSpeed', 'horizontal'; 'curveMerge', false};
for k = 1:size(fixed, 1)
    f = fixed{k, 1};
    if isfield(prob, f) && ~isempty(prob.(f)) && ~isequal(prob.(f), fixed{k, 2})
        bad{end+1} = sprintf('%s (고정 = %s)', f, mat2str(fixed{k, 2})); %#ok<AGROW>
    end
end
if ~isempty(bad)
    error('TrajOpt:retired', 'Retired feature: %s', strjoin(bad, ', '));
end
end
