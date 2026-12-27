function pp = optimize_interpolant(alpha, CL, CD, Cm)
arguments
    alpha double {mustBeVector}
    CL double {mustBeVector}
    CD double {mustBeVector}
    Cm double {mustBeVector}
end

x_fine = linspace(alpha(1), alpha(end), 400);
pp_ref_CL = makima(alpha, CL);
pp_ref_CD = makima(alpha, CD);
pp_ref_Cm = makima(alpha, Cm);

y_ref = [ppval(pp_ref_CL, x_fine);
         ppval(pp_ref_CD, x_fine);
         ppval(pp_ref_Cm, x_fine)];

% 重みはループ外で1回だけ計算
w = ones(size(x_fine));
n_edge = round(numel(x_fine) * 0.1);
w(1:n_edge) = 1.5;
w(end-n_edge+1:end) = 1.5;

N = 25;
N_min = 4;
num_starts = 1000;          % ウォームスタート併用なら 300 でも十分安定・高速
tol = [5e-3; 2e-3; 1e-3];

lsq_opts = optimoptions('lsqnonlin', ...
    'Display', 'off', ...
    'MaxIterations', 60, ...
    'StepTolerance', 1e-4, ...
    'FunctionTolerance', 1e-4);

ms = MultiStart('UseParallel', true, 'Display', 'off');

if isempty(gcp('nocreate'))
    parpool;
end

best_pp = [];
best_N = NaN;
best_max_err = [];
prev_t_opt = [];           % 1つ前の N の最適節点（ウォームスタート用）

max_consecutive_ng = 5;
consecutive_ng = 0;

fprintf('tol = [CL:%.1e, CD:%.1e, Cm:%.1e] を満たす最小の N を探索します...\n', tol(1), tol(2), tol(3));

while N >= N_min
    rng(N); % N ごとにシード固定（開始 N を変えても同じ結果になる）

    lb = repmat(x_fine(1) + deg2rad(0.1), 1, N - 1);
    ub = repmat(x_fine(end) - deg2rad(0.1), 1, N - 1);

    % 初期点: 1つ前の解から最も寄与が小さい節点を1つ抜く（初回は等間隔）
    if isempty(prev_t_opt)
        t_init = linspace(x_fine(1), x_fine(end), N + 1);
        t0 = t_init(2:end-1);
    else
        t0 = prune_one_knot(prev_t_opt, x_fine, y_ref, pp_ref_CL, pp_ref_CD, pp_ref_Cm, tol);
    end

    cost_fn = @(t) knot_residual_makima(t, x_fine, y_ref, pp_ref_CL, pp_ref_CD, pp_ref_Cm, tol, w);
    problem = createOptimProblem('lsqnonlin', ...
        'objective', cost_fn, ...
        'x0', t0, ...
        'lb', lb, ...
        'ub', ub, ...
        'options', lsq_opts);

    tic;
    [t_opt_ms, fval_ms] = run(ms, problem, num_starts);
    % ウォームスタート単体でもローカル探索して良い方を採用
    [t_opt_ws, fval_ws] = lsqnonlin(cost_fn, t0, lb, ub, lsq_opts);
    if fval_ws < fval_ms
        t_opt = sort(t_opt_ws);
    else
        t_opt = sort(t_opt_ms);
    end
    elapsed = toc;

    prev_t_opt = t_opt;

    breaks = [x_fine(1), t_opt, x_fine(end)];
    y_nodes = [ppval(pp_ref_CL, breaks);
               ppval(pp_ref_CD, breaks);
               ppval(pp_ref_Cm, breaks)];
    pp_cand = makima(breaks, y_nodes);

    y_comp_cand = ppval(pp_cand, x_fine);
    max_err = max(abs(y_ref - y_comp_cand), [], 2);

    is_ok = all(max_err <= tol);
    fprintf('N = %2d (%.1fs) | err = [%.2e, %.2e, %.2e] | %s\n', ...
        N, elapsed, max_err(1), max_err(2), max_err(3), ternary(is_ok, 'OK', 'NG'));

    if is_ok
        best_pp = pp_cand;
        best_N = N;
        best_max_err = max_err;
        consecutive_ng = 0;
    else
        consecutive_ng = consecutive_ng + 1;
        if ~isempty(best_pp) && consecutive_ng >= max_consecutive_ng
            fprintf('==> %d 回連続で NG のため探索を打ち切ります (採用: N = %d)\n', ...
                max_consecutive_ng, best_N);
            break;
        end
    end

    N = N - 1;
end

if isempty(best_pp)
    warning('開始時の N で tol を満たせませんでした。最後の結果を表示します。');
    pp = pp_cand;
else
    pp = best_pp;
    max_err = best_max_err;
    fprintf('\n==> 採用: N = %d | 最大誤差 -> CL: %.2e, CD: %.2e, Cm: %.2e\n', ...
        best_N, max_err(1), max_err(2), max_err(3));
end

% 以下、描画処理は元のまま同じ
y_comp = ppval(pp, x_fine);
nodes_y = ppval(pp, pp.breaks);
names = ["CL", "CD", "Cm"];

figure('Name', 'Parallel MultiStart Makima Optimization');
tiledlayout(2, 2);

for i = 1:3
    nexttile;
    plot(x_fine, y_ref(i,:), '-', 'LineWidth', 1.5, 'DisplayName', 'makima (ref)'); hold on;
    plot(x_fine, y_comp(i,:), '--', 'LineWidth', 1.5, 'DisplayName', sprintf('opt (N=%d)', pp.pieces));
    plot(pp.breaks, nodes_y(i,:), 'o', 'MarkerSize', 6, 'DisplayName', 'breaks');
    title(names(i));
    grid on;
    if i == 1, legend('Location', 'best'); end
end

nexttile;
dy_ref  = ppval(fnder(pp_ref_CL, 1), x_fine);
dy_comp = ppval(fnder(pp, 1), x_fine);
plot(x_fine, dy_ref, '-', 'LineWidth', 1.5, 'DisplayName', 'ref dCL/d\alpha'); hold on;
plot(x_fine, dy_comp(1,:), '--', 'LineWidth', 1.5, 'DisplayName', 'opt dCL/d\alpha');
title('dCL/d\alpha');
grid on;
legend('Location', 'best');
end

function out = ternary(cond, a, b)
    if cond, out = a; else, out = b; end
end

function t_next = prune_one_knot(t_prev, x_fine, y_ref, pp_ref_CL, pp_ref_CD, pp_ref_Cm, tol)
    m = numel(t_prev);
    best_err = inf;
    t_next = t_prev(1:end-1);
    for i = 1:m
        cand = t_prev([1:i-1, i+1:end]);
        breaks = [x_fine(1), cand, x_fine(end)];
        y_nodes = [ppval(pp_ref_CL, breaks);
                   ppval(pp_ref_CD, breaks);
                   ppval(pp_ref_Cm, breaks)];
        y_fit = makima(breaks, y_nodes, x_fine);
        e = max(max(abs((y_fit - y_ref) ./ tol), [], 2));
        if e < best_err
            best_err = e;
            t_next = cand;
        end
    end
end

function res = knot_residual_makima(t, x_fine, y_ref, pp_ref_CL, pp_ref_CD, pp_ref_Cm, tol, w)
    breaks = [x_fine(1), sort(t), x_fine(end)];
    if any(diff(breaks) < deg2rad(0.05))
        res = repmat(1e3, numel(y_ref), 1);
        return;
    end

    y_nodes = [ppval(pp_ref_CL, breaks);
               ppval(pp_ref_CD, breaks);
               ppval(pp_ref_Cm, breaks)];
    y_fit = makima(breaks, y_nodes, x_fine);

    e = (y_fit - y_ref) ./ tol;
    % tol を超えた点（または 0.8*tol を超えた点）を強く罰して最大誤差を抑える
    penalty = 1.0 + 3.0 * max(abs(e) - 0.8, 0);
    res = reshape((e .* penalty) .* w, [], 1);
end