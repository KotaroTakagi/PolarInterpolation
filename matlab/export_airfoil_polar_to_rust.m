function export_airfoil_polar_to_rust(pp_full, name, filepath)
%EXPORT_AIRFOIL_POLAR_TO_RUST pp_full を Rust の AirfoilPolar 定数ファイルとして出力する
%
% 引数:
%   pp_full    : [CL; CD; Cm] の 3次元ベクトル値 pp 構造体（[-pi, pi] 全域）
%   name       : 定数名（例: 'MH102'）
%   filepath   : 出力先パス（例: 'src/airfoils/mh102.rs'）
%   crate_name : （省略可）クレート名（既定: 'airfoil_pp'）

arguments
    pp_full struct
    name {mustBeTextScalar}
    filepath {mustBeTextScalar}
end
crate_name = "airfoil_polar";
% 右端 (+pi) を除いて breaks.len() == coefs.len() にする
breaks = pp_full.breaks(1:end-1);
n_seg  = pp_full.pieces;

assert(numel(breaks) == n_seg, ...
    'breaks(1:end-1) の長さ (%d) と pieces (%d) が一致しません。', numel(breaks), n_seg);

% MATLAB のベクトル値 pp の coefs は [dim * pieces, order] の並び
% dim=1: CL, dim=2: CD, dim=3: Cm が区間ごとに交互に入っている想定
dim = prod(pp_full.dim);
assert(dim == 3, 'pp_full の出力次元は 3 ([CL; CD; Cm]) である必要があります。');

coefs = reshape(pp_full.coefs, dim, n_seg, pp_full.order);
% coefs(d, seg, 1:4) -> [c3, c2, c1, c0] (降べき順 = Horner 法そのまま)

% 出力ディレクトリが無ければ作成
out_dir = fileparts(char(filepath));
if ~isempty(out_dir) && ~isfolder(out_dir)
    mkdir(out_dir);
end

fid = fopen(filepath, 'w');
assert(fid ~= -1, 'ファイルを開けませんでした: %s', filepath);
cleanup_obj = onCleanup(@() fclose(fid));

fprintf(fid, 'use %s::AirfoilPolar;\n\n', crate_name);
fprintf(fid, 'pub const %s: AirfoilPolar = AirfoilPolar {\n', upper(name));

% breaks
fprintf(fid, '    breaks: &[\n');
for s = 1:n_seg
    fprintf(fid, '        %.17g,\n', breaks(s));
end
fprintf(fid, '    ],\n');

% pp_cl, pp_cd, pp_cm
field_names = ["pp_cl", "pp_cd", "pp_cm"];
for d = 1:3
    fprintf(fid, '    %s: &[\n', field_names(d));
    for s = 1:n_seg
        c = squeeze(coefs(d, s, :));
        fprintf(fid, '        [%.17g, %.17g, %.17g, %.17g],\n', c(1), c(2), c(3), c(4));
    end
    fprintf(fid, '    ],\n');
end

fprintf(fid, '};\n');
fprintf('Exported %s (%d segments) -> %s\n', upper(name), n_seg, filepath);
end