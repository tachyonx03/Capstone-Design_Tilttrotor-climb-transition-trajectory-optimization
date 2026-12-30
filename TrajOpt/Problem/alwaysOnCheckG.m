function alwaysOnCheckG(prob)
%ALWAYSONCHECKG  항상 켜진 제약을 끄려는 설정을 거부함 (2026-11-04).
%
%   alwaysOnCheckG(prob)      transition_problem / back_transition_problem 시작에서 부름
%
%   항상 켜진 제약 (요구사항.md "고도 침하 X", "틸트 선형 명령", 호버 하강,
%   구동기 한계) - 끄는 옵션 없음
%     altMonotone   천이 : 게이트 이후 고도가 내려가지 않음
%     tiltOneWay    천이 : 틸트 명령은 순항 쪽으로만 / 역천이 : 호버 쪽으로만
%     sinkProfile   역천이 : 고도별 착륙 하강 속도 상한 (designSpecG s.back.sink x
%                   s.plan.sinkFactor).  다른 값의 구조체는 받음, 끄기만 안 됨
%     rotorRateAcc / rotorRateDec   로터 회전수 변화율 상한 (designSpecG s.plan,
%                   50 rev/s^2 [임시값, 모터 실측 전]).  무한대 = 끄기 -> 안 됨
%
%   true 를 넣는 옛 실행 스크립트 · 저장된 설정은 그대로 통과 (이미 켜진 것과 같음).
%   끄는 값을 넣으면 조용히 무시하지 않고 에러.
%
%   See also RETIREDCHECKG, DESIGNSPECG.

bad = {};
isOn = @(v) (islogical(v) || isnumeric(v)) && isscalar(v) && v ~= 0;
for f = {'altMonotone', 'tiltOneWay'}
    if isfield(prob, f{1}) && ~isempty(prob.(f{1})) && ~isOn(prob.(f{1}))
        bad{end+1} = sprintf('%s = false', f{1}); %#ok<AGROW>
    end
end
if isfield(prob, 'sinkProfile') && ~isempty(prob.sinkProfile) ...
        && ~isstruct(prob.sinkProfile) && ~isOn(prob.sinkProfile)
    bad{end+1} = 'sinkProfile = false';
end
for f = {'rotorRateAcc', 'rotorRateDec'}
    if isfield(prob, f{1}) && ~isempty(prob.(f{1}))
        v = prob.(f{1});
        if ~isnumeric(v) || ~isscalar(v) || ~isfinite(v) || v <= 0
            bad{end+1} = sprintf('%s = %s (유한한 양수여야 함)', f{1}, mat2str(v)); %#ok<AGROW>
        end
    end
end
if ~isempty(bad)
    error('TrajOpt:alwaysOn', ...
          'Always on since 2026-11-04 (항상 켜진 제약, 끌 수 없음): %s', strjoin(bad, ', '));
end
end
