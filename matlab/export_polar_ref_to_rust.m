function export_polar_ref_to_rust(pp_full, name, filepath)
%EXPORT_POLAR_REF_TO_RUST Rust の結合テスト用に (alpha, CL, CD, Cm, dCL, dCD, dCm) の照合表を出力

arguments
    pp_full struct
    name {mustBeTextScalar}
    filepath {mustBeTextScalar}
end

dpp_full = fnder(pp_full, 1);

% 各区間の左端・中点・さらに ±pi 付近をサンプル
b = pp_full.breaks;
a_left = b(1:end-1);
a_mid  = 0.5 * (b(1:end-1) + b(2:end));
a_test = sort([a_left, a_mid]);

% +pi は [-pi, pi) の外なので除外
a_test = a_test(a_test < pi);

Y  = ppval(pp_full, a_test);
dY = ppval(dpp_full, a_test);

fid = fopen(filepath, 'w');
assert(fid ~= -1, 'ファイルを開けませんでした: %s', filepath);
cleanup_obj = onCleanup(@() fclose(fid));

fprintf(fid, '// Format: (alpha, cl, cd, cm, dcl, dcd, dcm)\n\n');
fprintf(fid, 'pub const %s_REF: &[(f64, f64, f64, f64, f64, f64, f64)] = &[\n', upper(name));
for i = 1:numel(a_test)
    fprintf(fid, '    (%.17g, %.17g, %.17g, %.17g, %.17g, %.17g, %.17g),\n', ...
        a_test(i), Y(1,i), Y(2,i), Y(3,i), dY(1,i), dY(2,i), dY(3,i));
end
fprintf(fid, '];\n');
end