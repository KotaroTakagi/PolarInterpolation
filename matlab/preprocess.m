function [a_use, CL_use, CD_use, Cm_use, alpha0,info] = preprocess(a_raw, CL_raw, CD_raw, Cm_raw)
a_raw  = a_raw(:);
CL_raw = CL_raw(:);
CD_raw = CD_raw(:);
Cm_raw = Cm_raw(:);

[a_raw, sort_idx] = sort(a_raw);
CL_raw = CL_raw(sort_idx);
CD_raw = CD_raw(sort_idx);
Cm_raw = Cm_raw(sort_idx);

CL_det = movmean(CL_raw, 5);
dCL    = diff(CL_det) ./ diff(a_raw);

[~, idx_zero] = min(abs(a_raw));

rel_pos_stall = find(dCL(idx_zero:end) < 0, 1, 'first');
if isempty(rel_pos_stall)
    idx_max = length(a_raw);
    idx_end = length(a_raw);
else
    idx_max = idx_zero + rel_pos_stall - 1;
    rel_pos_bottom = find(dCL(idx_max+1:end) > 0, 1, 'first');
    if isempty(rel_pos_bottom)
        idx_end = length(a_raw);
    else
        approx_end = idx_max + rel_pos_bottom;
        win = max(1, approx_end-3) : min(length(a_raw), approx_end+3);
        [~, offset] = min(CL_raw(win));
        idx_end = win(offset);
    end
end

rel_neg_stall = find(dCL(1:idx_zero-1) < 0, 1, 'last');
if isempty(rel_neg_stall)
    idx_min   = 1;
    idx_start = 1;
else
    idx_min = rel_neg_stall + 1;
    rel_neg_peak = find(dCL(1:idx_min-2) > 0, 1, 'last');
    if isempty(rel_neg_peak)
        idx_start = 1;
    else
   
        approx_start = rel_neg_peak + 1;
        win = max(1, approx_start-3) : min(length(a_raw), approx_start+3);
        [~, offset] = max(CL_raw(win));
        idx_start = win(offset);
    end
end

a_use  = a_raw(idx_start:idx_end);
CL_use = CL_raw(idx_start:idx_end);
CD_use = CD_raw(idx_start:idx_end);
Cm_use = Cm_raw(idx_start:idx_end);


a_lin  = a_raw(idx_min:idx_max);
CL_lin = CL_raw(idx_min:idx_max);

cross_idx = find(CL_lin(1:end-1) <= 0 & CL_lin(2:end) > 0, 1, 'first');
if ~isempty(cross_idx)
    a1  = a_lin(cross_idx);     a2  = a_lin(cross_idx + 1);
    cl1 = CL_lin(cross_idx);    cl2 = CL_lin(cross_idx + 1);
    alpha_zero_lift = a1 - cl1 * (a2 - a1) / (cl2 - cl1);
else
    [min_abs_cl, min_idx] = min(abs(CL_lin));
    if min_abs_cl < 1e-4
        alpha_zero_lift = a_lin(min_idx);
    else
        alpha_zero_lift = NaN;
    end
end

% 負の失速ピークより外側（ポストストール域）だけで段差を探す
dCL_da = abs(diff(CL_use) ./ diff(a_use));
jump_thresh = 10.0; % 通常は 2π ≈ 6.3 rad^-1 以下。10 を超えたら不連続な段差とみなす

% 負側：idx_min より左側だけチェック
bad_neg = find(dCL_da > jump_thresh & a_use(1:end-1) < a_raw(idx_min), 1, 'last');
if ~isempty(bad_neg)
    a_use  = a_use(bad_neg+1 : end);
    CL_use = CL_use(bad_neg+1 : end);
    CD_use = CD_use(bad_neg+1 : end);
    Cm_use = Cm_use(bad_neg+1 : end);
    idx_start = idx_start + bad_neg; % info.idx_range もズレないように更新
end

% 正側も同じようにケアしておく（念のため）
dCL_da = abs(diff(CL_use) ./ diff(a_use));
bad_pos = find(dCL_da > jump_thresh & a_use(2:end) > a_raw(idx_max), 1, 'first');
if ~isempty(bad_pos)
    a_use  = a_use(1 : bad_pos);
    CL_use = CL_use(1 : bad_pos);
    CD_use = CD_use(1 : bad_pos);
    Cm_use = Cm_use(1 : bad_pos);
    idx_end = idx_start + bad_pos - 1;
end

alpha0 = alpha_zero_lift;
info.alpha_min_stall = a_raw(idx_min);
info.alpha_max_stall = a_raw(idx_max);
info.alpha_range     = [a_use(1), a_use(end)];
info.idx_range       = [idx_start, idx_end];
end