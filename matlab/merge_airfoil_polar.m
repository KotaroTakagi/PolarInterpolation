
polar_path1 = "./polardata/mh102.txt";
polar_path2 = "./polardata/naca23015.txt";
out_dir = "../test2/";
export_ref = false;

% ベース名抽出 (例: "polardata/mh102.txt" -> "mh102")
[~, base_name, ~] = fileparts(char(polar_path1));
inst_name = "polar_" + base_name;
rs_filename = fullfile(char(out_dir), char(inst_name) + ".rs");

%% 1. データ読み込み・前処理
testdata = readPolarData(polar_path1);
testdata2 = readPolarData(polar_path2);

[a_raw, ia] = unique(deg2rad(testdata.alpha), 'sorted');
[a_raw2, ia2] = unique(deg2rad(testdata2.alpha),'sorted');

CL_raw = testdata.CL(ia);
CD_raw = testdata.CD(ia);
Cm_raw = testdata.Cm(ia);

CL_raw2 = testdata2.CL(ia2);
CD_raw2 = testdata2.CD(ia2);
Cm_raw2 = testdata2.Cm(ia2);

x_fine = linspace(max(a_raw(1),a_raw2(1)), min(a_raw(end),a_raw2(end)), 1000);
pp_ref_CL = makima(a_raw, CL_raw);
pp_ref_CD = makima(a_raw, CD_raw);
pp_ref_Cm = makima(a_raw, Cm_raw);
pp_ref_CL2 = makima(a_raw2, CL_raw2);
pp_ref_CD2 = makima(a_raw2, CD_raw2);
pp_ref_Cm2 = makima(a_raw2, Cm_raw2);

CL_merge = (ppval(pp_ref_CL,x_fine) + ppval(pp_ref_CL2,x_fine))/2.0;
CD_merge = (ppval(pp_ref_CD,x_fine) + ppval(pp_ref_CD2,x_fine))/2.0;
Cm_merge = (ppval(pp_ref_Cm,x_fine) + ppval(pp_ref_Cm2,x_fine))/2.0;

[a_use,CL_use,CD_use,Cm_use,alpha0,info] = preprocess(x_fine,CL_merge,CD_merge,Cm_merge);
CDmax = decideCDmax(2.5);

fprintf('=== [%s] ===\n', base_name);
fprintf('失速ピーク: 負 = %.2f rad, 正 = %.2f rad\n', info.alpha_min_stall, info.alpha_max_stall);
fprintf('採用範囲  : %.2f rad 〜 %.2f rad (点数: %d / %d)\n', ...
    info.alpha_range(1), info.alpha_range(2), length(a_use), length(a_raw));

%% 2. 内挿 pp 最適化 + ブリッジ + 外挿パラメータ決定
pp_raw = optimize_interpolant(a_use, CL_use, CD_use, Cm_use);
pp = append_viterna_bridges(pp_raw, alpha0, CDmax);

alpha_edge = [pp.breaks(1), pp.breaks(end)];
v_neg = ppval(pp, alpha_edge(1));
v_pos = ppval(pp, alpha_edge(2));
dpp = fnder(pp, 1);
dv_neg = ppval(dpp, alpha_edge(1));
dv_pos = ppval(dpp, alpha_edge(2));

[CP1, dCP1] = calc_CP_dCP(alpha_edge(1), v_neg(1), v_neg(2), v_neg(3), dv_neg(1), dv_neg(2), dv_neg(3));
[CP2, dCP2] = calc_CP_dCP(alpha_edge(2), v_pos(1), v_pos(2), v_pos(3), dv_pos(1), dv_pos(2), dv_pos(3));
[A1, A2, B1, B2, BC, CC] = decide_fac(alpha_edge, alpha0, CDmax, ...
    [v_neg(1), v_pos(1)], [v_neg(2), v_pos(2)], [CP1, CP2], [dCP1, dCP2]);

%% 3. 外挿区間を片側 K=2 の 3次エルミート補間で焼き込み、1本の pp_full を生成
K = 2; % 片側の追加区間数（内部節点 1 個）

eval_ref = @(a) [
    CLInterpolant(a, alpha0, pp, A1, A2);
    CDInterpolant(a, alpha0, pp, 0.1, B1, B2, BC);
    CmInterpolant(a, alpha0, pp, CC, A1, A2, B1, B2, BC, 0.1)
];

% ±pi での値と傾きを左右で平均し、ラップ境界の C1 連続を厳密に保証
h_diff = 1e-4;
v_m  = eval_ref(-pi);
dv_m = (eval_ref(-pi + h_diff) - eval_ref(-pi)) / h_diff;
v_p  = eval_ref(pi);
dv_p = (eval_ref(pi) - eval_ref(pi - h_diff)) / h_diff;

v_seam  = 0.5 * (v_m + v_p);
dv_seam = 0.5 * (dv_m + dv_p);

pp_neg = fit_extrap_hermite(-pi, pp.breaks(1), eval_ref, K, v_seam, dv_seam, v_neg, dv_neg, h_diff);
pp_pos = fit_extrap_hermite(pp.breaks(end), pi, eval_ref, K, v_pos, dv_pos, v_seam, dv_seam, h_diff);

breaks_full = [pp_neg.breaks(1:end-1), pp.breaks(1:end-1), pp_pos.breaks];
coefs_full  = [pp_neg.coefs; pp.coefs; pp_pos.coefs];
pp_full     = mkpp(breaks_full, coefs_full, 3);
dpp_full    = fnder(pp_full, 1);

fprintf('K=%d nodes neg [deg]: %s\n', K, mat2str(rad2deg(pp_neg.breaks), 4));
fprintf('K=%d nodes pos [deg]: %s\n', K, mat2str(rad2deg(pp_pos.breaks), 4));
fprintf('pp_full 総区間数: %d (breaks 長さ: %d)\n', pp_full.pieces, length(pp_full.breaks));

%% 4. Rust ファイル出力
export_airfoil_polar_to_rust(pp_full, inst_name, rs_filename);
if export_ref
    ref_filename = fullfile(char(out_dir), char(inst_name) + "_ref.rs");
    export_polar_ref_to_rust(pp_full, inst_name, ref_filename);
end

%% 5. 確認用グラフ 1: 前処理・Viterna 接続・CP 確認（2x2 に統合）
figure('Color', 'w', 'Name', sprintf('[%s] 前処理・接続確認', base_name));
tl1 = tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% 左上: CL 切り抜き範囲確認
nexttile;
plot(rad2deg(a_raw), CL_raw, 'Color', [0.7 0.7 0.7], 'LineWidth', 1.2, 'DisplayName', 'Raw');
hold on; grid on;
plot(rad2deg(a_use), CL_use, 'b-', 'LineWidth', 1.8, 'DisplayName', 'Cropped');
xline(rad2deg(info.alpha_range(1)), '--r', 'HandleVisibility', 'off');
xline(rad2deg(info.alpha_range(2)), '--r', 'HandleVisibility', 'off');
xlabel('\alpha [deg]'); ylabel('C_L');
title('Post-Stall Cropping');
legend('Location', 'best');

% 右上: CP 接続確認
nexttile;
plot(testdata.alpha, 0.25 - testdata.Cm ./ (cosd(testdata.alpha).*testdata.CL + sind(testdata.alpha).*testdata.CD), ...
    'Color', [0.7 0.7 0.7], 'DisplayName', 'Raw data');
hold on; grid on;
a_pp = linspace(pp.breaks(1), pp.breaks(end), 500);
v_pp = ppval(pp, a_pp);
CN_pp = v_pp(1,:).*cos(a_pp) + v_pp(2,:).*sin(a_pp);
CP_pp = 0.25 - v_pp(3,:) ./ CN_pp;
plot(rad2deg(a_pp), CP_pp, 'b-', 'LineWidth', 2, 'DisplayName', 'pp (bridge)');
a_neg_deg = linspace(-90, rad2deg(pp.breaks(1)), 200);
a_pos_deg = linspace(rad2deg(pp.breaks(end)), 90, 200);
plot(a_neg_deg, CPextrapolant(deg2rad(a_neg_deg), CC(1)), 'r-', 'LineWidth', 1.5, 'DisplayName', 'extrap neg');
plot(a_pos_deg, CPextrapolant(deg2rad(a_pos_deg), CC(2)), 'y-', 'LineWidth', 1.5, 'DisplayName', 'extrap pos');
plot(rad2deg(alpha_edge), [CP1, CP2], 'ko', 'MarkerFaceColor', 'k', 'DisplayName', 'edge');
ylim([-0.2, 0.8]); xlabel('\alpha [deg]'); ylabel('C_P');
title('C_P Continuity');
legend('Location', 'best');

% 左下・右下: CL/CD/Cm の生データ vs 全域 Ref
a_deg = linspace(-180, 180, 3601);
a_rad = deg2rad(a_deg);
Y_ref = eval_ref(a_rad);
Y_fit = ppval(pp_full, a_rad);
dY_fit = ppval(dpp_full, a_rad);

nexttile;
plot(testdata.alpha, testdata.CL, 'o', 'MarkerSize', 3, 'Color', [0.7 0.7 0.7], 'DisplayName', 'Raw C_L');
hold on; grid on;
plot(a_deg, Y_ref(1,:), 'k-', 'LineWidth', 1.4, 'DisplayName', 'Ref C_L');
plot(a_deg, Y_fit(1,:), 'r--', 'LineWidth', 1.2, 'DisplayName', 'pp\_full C_L');
xlabel('\alpha [deg]'); ylabel('C_L');
title('C_L Full Range');
legend('Location', 'best');

nexttile;
plot(testdata.alpha, testdata.CD, 'o', 'MarkerSize', 3, 'Color', [0.7 0.7 0.7], 'DisplayName', 'Raw C_D');
hold on; grid on;
plot(a_deg, Y_ref(2,:), 'k-', 'LineWidth', 1.4, 'DisplayName', 'Ref C_D');
plot(a_deg, Y_fit(2,:), 'r--', 'LineWidth', 1.2, 'DisplayName', 'pp\_full C_D');
xlabel('\alpha [deg]'); ylabel('C_D');
title('C_D Full Range');
legend('Location', 'best');

title(tl1, sprintf('%s - 前処理・接続・係数比較', base_name));

%% 6. 確認用グラフ 2: pp_full 全域（係数 & 1階微分）+ ±180° 境界拡大（3x2）
figure('Color', 'w', 'Name', sprintf('[%s] pp_full & C1連続性確認', base_name));
tl2 = tiledlayout(3, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

a_wrap_deg = linspace(150, 210, 601);
a_wrap_rad = mod(deg2rad(a_wrap_deg) + pi, 2*pi) - pi;
Y_wrap  = ppval(pp_full, a_wrap_rad);
dY_wrap = ppval(dpp_full, a_wrap_rad);

titles  = {'C_L', 'C_D', 'C_m'};
dtitles = {'dC_L/d\alpha', 'dC_D/d\alpha', 'dC_m/d\alpha'};

for d = 1:3
    % 左列: 全域の係数（Ref vs pp_full）
    nexttile;
    plot(a_deg, Y_ref(d, :), 'k-', 'LineWidth', 1.6, 'DisplayName', 'Ref');
    hold on; grid on;
    plot(a_deg, Y_fit(d, :), 'r--', 'LineWidth', 1.3, 'DisplayName', 'pp\_full');
    xline(rad2deg(pp.breaks(1)), ':', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
    xline(rad2deg(pp.breaks(end)), ':', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
    ylabel(titles{d});
    if d == 1, title('全域係数 (Ref vs pp\_full)'); legend('Location', 'best'); end
    if d == 3, xlabel('\alpha [deg]'); end

    % 右列: ±180° 境界をまたぐ 1階微分
    nexttile;
    plot(a_wrap_deg, dY_wrap(d, :), 'b-', 'LineWidth', 1.5, 'DisplayName', 'd(pp\_full)/d\alpha');
    hold on; grid on;
    xline(180, '--k', '±180° seam', 'LabelVerticalAlignment', 'bottom', 'HandleVisibility', 'off');
    ylabel(dtitles{d});
    if d == 1, title('1階微分 (±180° 境界 150°〜210°)'); end
    if d == 3, xlabel('\alpha [deg]'); end
end
title(tl2, sprintf('%s - pp\\_full (K=%d, pieces=%d) 全域 & ラップ境界確認', ...
    base_name, K, pp_full.pieces));


%% === ローカル関数：片側外挿の K 区間 3次エルミート最適化 ===
function pp_out = fit_extrap_hermite(aL, aR, eval_ref, K, vL, dvL, vR, dvR, h)
    a_s = linspace(aL, aR, 200);
    Y_s = eval_ref(a_s);

    vL = vL(:); dvL = dvL(:);
    vR = vR(:); dvR = dvR(:);

    if K == 1
        pp_out = build_hermite_pp([aL, aR], [vL, vR], [dvL, dvR]);
        return;
    end

    t0 = linspace(0, 1, K + 1);
    x0 = t0(2:end-1);

    obj = @(u) hermite_loss(u, aL, aR, a_s, Y_s, eval_ref, vL, dvL, vR, dvR, h);
    opts = optimset('Display', 'off', 'TolX', 1e-4, 'TolFun', 1e-5, 'MaxIter', 200);
    x_opt = fminsearch(obj, x0, opts);

    nodes = [aL, aL + (aR - aL) * sort(clamp01(x_opt)), aR];
    [V, dV] = sample_nodes(nodes, eval_ref, vL, dvL, vR, dvR, h);
    pp_out = build_hermite_pp(nodes, V, dV);
end

function loss = hermite_loss(u, aL, aR, a_s, Y_s, eval_ref, vL, dvL, vR, dvR, h)
    if any(u <= 0.02) || any(u >= 0.98) || any(diff(sort(u)) < 0.02)
        loss = 1e6;
        return;
    end
    nodes = [aL, aL + (aR - aL) * sort(u), aR];
    [V, dV] = sample_nodes(nodes, eval_ref, vL, dvL, vR, dvR, h);
    pp_tmp = build_hermite_pp(nodes, V, dV);
    Y_hat = ppval(pp_tmp, a_s);
    loss = mean((Y_hat(:) - Y_s(:)).^2);
end

function [V, dV] = sample_nodes(nodes, eval_ref, vL, dvL, vR, dvR, h)
    n = length(nodes);
    V  = zeros(3, n);
    dV = zeros(3, n);
    V(:, 1)   = vL;   dV(:, 1)   = dvL;
    V(:, end) = vR;   dV(:, end) = dvR;
    for i = 2:(n - 1)
        a = nodes(i);
        V(:, i)  = eval_ref(a);
        dV(:, i) = (eval_ref(a + h) - eval_ref(a - h)) / (2 * h);
    end
end

function pp_h = build_hermite_pp(x, y, dy)
    n_seg = length(x) - 1;
    coefs = zeros(3 * n_seg, 4);
    for s = 1:n_seg
        h = x(s+1) - x(s);
        for d = 1:3
            y0 = y(d, s);   y1 = y(d, s+1);
            m0 = dy(d, s);  m1 = dy(d, s+1);
            c0 = (2*y0 - 2*y1 + h*m0 + h*m1) / h^3;
            c1 = (-3*y0 + 3*y1 - 2*h*m0 - h*m1) / h^2;
            c2 = m0;
            c3 = y0;
            coefs(3*(s-1) + d, :) = [c0, c1, c2, c3];
        end
    end
    pp_h = mkpp(x, coefs, 3);
end

function u = clamp01(u)
    u = min(max(u, 0.02), 0.98);
end