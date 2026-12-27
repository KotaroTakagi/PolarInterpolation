function pp_out = append_viterna_bridges(pp, alpha0, CDmax)
% 1. 元の pp の両端での値・1階微分を取得（2階微分はもう不要）
dpp = fnder(pp, 1);

a_neg = pp.breaks(1);
a_pos = pp.breaks(end);

y_neg = ppval(pp, a_neg);   dy_neg = ppval(dpp, a_neg);
y_pos = ppval(pp, a_pos);   dy_pos = ppval(dpp, a_pos);

% 2. Viterna 係数を計算（pp の端の値を使用）
[A1, A2, B1, B2, ~, ~] = decide_fac([a_neg, a_pos], alpha0, CDmax, ...
    [y_neg(1), y_pos(1)], [y_neg(2), y_pos(2)], [0, 0], [0, 0]);

% 3. Viterna の CL とその 1 階微分（数値微分で汎用化）
eps_a = 1e-4;
vit_cl_neg  = @(a) CLextrapolant(a - alpha0, A1(1), A2(1));
vit_cl_pos  = @(a) CLextrapolant(a - alpha0, A1(2), A2(2));
dvit_cl_neg = @(a) (vit_cl_neg(a + eps_a) - vit_cl_neg(a - eps_a)) / (2 * eps_a);
dvit_cl_pos = @(a) (vit_cl_pos(a + eps_a) - vit_cl_pos(a - eps_a)) / (2 * eps_a);

% 4. 左右のブリッジ幅 da_opt と CL のエルミート係数を決定（単調性臨界幅）
[da_neg, c_cl_neg] = find_smooth_bridge(a_neg, y_neg(1), dy_neg(1), ...
    vit_cl_neg, dvit_cl_neg, -1);
[da_pos, c_cl_pos] = find_smooth_bridge(a_pos, y_pos(1), dy_pos(1), ...
    vit_cl_pos, dvit_cl_pos, +1);

% 5. 同じブリッジ幅 da_neg, da_pos で CD も 3 次エルミート係数を作る
vit_cd_neg  = @(a) B1(1)*sin(a - alpha0).^2 + B2(1)*cos(a - alpha0);
vit_cd_pos  = @(a) B1(2)*sin(a - alpha0).^2 + B2(2)*cos(a - alpha0);
dvit_cd_neg = @(a) B1(1)*sin(2*(a - alpha0)) - B2(1)*sin(a - alpha0);
dvit_cd_pos = @(a) B1(2)*sin(2*(a - alpha0)) - B2(2)*sin(a - alpha0);

c_cd_neg = hermite_coefs(da_neg, vit_cd_neg(a_neg - da_neg), y_neg(2), ...
    dvit_cd_neg(a_neg - da_neg), dy_neg(2));
c_cd_pos = hermite_coefs(da_pos, y_pos(2), vit_cd_pos(a_pos + da_pos), ...
    dy_pos(2), dvit_cd_pos(a_pos + da_pos));

% 6. Cm は CP（圧力中心）が 0.50 をオーバーシュートしないように逆算して 3 次エルミートで繋ぐ
c_cm_neg = build_cm_bridge(a_neg, da_neg, y_neg, dy_neg, ...
    vit_cl_neg(a_neg - da_neg), dvit_cl_neg(a_neg - da_neg), ...
    vit_cd_neg(a_neg - da_neg), dvit_cd_neg(a_neg - da_neg), -1);

c_cm_pos = build_cm_bridge(a_pos, da_pos, y_pos, dy_pos, ...
    vit_cl_pos(a_pos + da_pos), dvit_cl_pos(a_pos + da_pos), ...
    vit_cd_pos(a_pos + da_pos), dvit_cd_pos(a_pos + da_pos), +1);

% 7. pp 構造体に結合（breaks を左右 +1 ずつ、coefs を左右 +3 行ずつ追加）
new_breaks = [a_neg - da_neg, pp.breaks, a_pos + da_pos];
new_coefs  = [c_cl_neg; c_cd_neg; c_cm_neg; ...
    pp.coefs; ...
    c_cl_pos; c_cd_pos; c_cm_pos];

pp_out = mkpp(new_breaks, new_coefs, pp.dim);
end

function [da_opt, c_bridge] = find_smooth_bridge(a_edge, y0, m0, vit_fn, dvit_fn, dir)
da_min = deg2rad(1.0);
da_max = deg2rad(15.0); % 大波を防ぐ上限

% 区間全体の曲げエネルギー ∫ (p'')^2 dt を最小化する
% （短すぎるコブを強く嫌い、かつ da_max で大波を止める）
f_energy = @(da) bending_energy(da, a_edge, y0, m0, vit_fn, dvit_fn, dir);

da_opt = fminbnd(f_energy, da_min, da_max);

a1 = a_edge + dir * da_opt;
y1 = vit_fn(a1);
m1 = dvit_fn(a1);

fprintf('a_edge=%.2f, dir=%+d | da_opt=%.2f deg | m0=%.3f, m1=%.3f\n', ...
    rad2deg(a_edge), dir, rad2deg(da_opt), m0, m1);

if dir > 0
    c_bridge = hermite_coefs(da_opt, y0, y1, m0, m1);
else
    c_bridge = hermite_coefs(da_opt, y1, y0, m1, m0);
end
end

function E = bending_energy(da, a_edge, y0, m0, vit_fn, dvit_fn, dir)
a1 = a_edge + dir * da;
y1 = vit_fn(a1);
m1 = dvit_fn(a1);

if dir > 0
    c = hermite_coefs(da, y0, y1, m0, m1);
else
    c = hermite_coefs(da, y1, y0, m1, m0);
end
% ∫_0^da (6*c0*t + 2*c1)^2 dt = 12*c0^2*da^3 + 12*c0*c1*da^2 + 4*c1^2*da
c0 = c(1); c1 = c(2);
E = 12*c0^2*da^3 + 12*c0*c1*da^2 + 4*c1^2*da;
end

function c = hermite_coefs(h, y0, y1, m0, m1)
c3 = y0;
c2 = m0;
c1 = (3*(y1 - y0) - (2*m0 + m1)*h) / h^2;
c0 = (2*(y0 - y1) + (m0 + m1)*h) / h^3;
c  = [c0, c1, c2, c3];
end

function c_cm = build_cm_bridge(a_edge, da, y0, dy0, cl1, dcl1, cd1, dcd1, dir)
% 1. 始点（a_edge）での CN, dCN, CP, dCP を計算
cn0  = y0(1) * cos(a_edge) + y0(2) * sin(a_edge);
dcn0 = (dy0(1) + y0(2)) * cos(a_edge) + (dy0(2) - y0(1)) * sin(a_edge);

cp0  = 0.25 - y0(3) / cn0;
dcp0 = -(dy0(3) * cn0 - y0(3) * dcn0) / (cn0^2); % dCP/dalpha

% 2. 既存の calc_CPfac を使って「a_edge から直接 CPextrapolant した理想軌道」を作る
%    ※ dcp0 が急すぎて 0.50 を突き抜けるのを防ぐため、単調性条件でクランプする
h_total = pi/2 - abs(a_edge);
S_cp    = (0.5 - cp0) / h_total;     % 0.5 へ真っ直ぐ向かう平均の傾き (dCP/d|alpha|)
dcp0_eff = dir * dcp0;               % abs(alpha) 方向の傾き

if sign(dcp0_eff) ~= sign(S_cp)
    dcp0_eff = 0;
elseif abs(dcp0_eff) > 3 * abs(S_cp)
    dcp0_eff = 3 * S_cp;
end

cc_ideal = calc_CPfac(a_edge, cp0, dcp0_eff, 1);

% 3. ブリッジ終点 a1 での理想の CP1 と dCP1/dalpha をサンプリング
a1 = a_edge + dir * da;
t1 = abs(a1) - pi/2; % CPextrapolant の内部座標（負の値）

cp1 = (cc_ideal.a * t1 + cc_ideal.b) * (t1^2) + 0.5;
dcp1_dt = (3 * cc_ideal.a * t1 + 2 * cc_ideal.b) * t1; % dCP/d|alpha|
dcp1 = sign(a1) * dcp1_dt;                             % dCP/dalpha

% 4. 終点での CN, dCN から Cm1, dCm1 を逆算: Cm = CN * (0.25 - CP)
cn1  = cl1 * cos(a1) + cd1 * sin(a1);
dcn1 = (dcl1 + cd1) * cos(a1) + (dcd1 - cl1) * sin(a1);

cm1  = cn1 * (0.25 - cp1);
dcm1 = dcn1 * (0.25 - cp1) - cn1 * dcp1;

% 5. 始点の (Cm0, dCm0) と終点の (Cm1, dCm1) を 3 次エルミートで繋ぐ
if dir > 0
    c_cm = hermite_coefs(da, y0(3), cm1, dy0(3), dcm1);
else
    c_cm = hermite_coefs(da, cm1, y0(3), dcm1, dy0(3));
end
end