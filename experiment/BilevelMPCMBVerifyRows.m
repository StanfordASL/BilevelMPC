function Q = BilevelMPCMBVerifyRows(rows, core, maxRank)
    %BILEVELMPCMBVERIFYROWS Verify normal indices/rank; optionally return the verified input-space basis.
    assert(numel(rows) == maxRank - double(core.dimensions.m) && all(isfinite(rows)) && ...
        all(rows == round(rows)) && numel(unique(rows)) == numel(rows) && ...
        all(rows >= 1 & rows <= size(core.lower.A, 1)), ...
        'BilevelMPCMBVerifyRows:Rows', 'Expected independent normal indices for the requested rank.');
    Q = orth(double(core.lower.H) \ (double(core.lower.Ctheta) * kron(ones(core.dimensions.N, 1), eye(core.dimensions.m))));
    assert(size(Q, 2) == core.dimensions.m, 'BilevelMPCMBVerifyRows:Rank', 'Bad base rank.');
    for k = 1:numel(rows)
        direction = double(core.lower.H) \ double(core.lower.A(rows(k), :)).';
        v = direction - Q * (Q.' * direction);
        v = v - Q * (Q.' * v);
        assert(norm(v) > 1e-9 * norm(direction), ...
            'BilevelMPCMBVerifyRows:Rank', 'Dependent cached normal.');
        Q = [Q, v / norm(v)]; %#ok<AGROW>
    end
end
