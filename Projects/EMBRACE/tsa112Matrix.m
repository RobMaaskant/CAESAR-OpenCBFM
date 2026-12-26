function Z = tsa112Matrix(Const, rows, cols)
    % TSA112MATRIX Reuse ordered interactions between translated groups of RWGs.
    % The geometry is fixed for one run and all matrices stay in MATLAB memory.
    % A group joins the same ordered pair of sheets, including their ground tiles.
    % Comparing every signed triangle prevents mixing different junction branches.
    persistent key group members shape centre geometry values used queue head last k eta
    if nargin == 0
        clear key group members shape centre geometry values used queue head last k eta
        return
    end
    if isempty(key) || ~strcmp(key, Const.ProjectPath)
        assert(~Const.InfGndPlane && isscalar(Const.Freq) && isempty(Const.MetalProperties));
        f = fullfile(Const.ProjectPath, Const.OutputDirName);
        d = load(fullfile(f, 'MeshOfEntireStructure.mat'), 'Geom', 'Mesh');
        a = load(fullfile(f, 'Temp', 'BlockAndPolygonData.mat'), 'TrianglesPerBlock');
        t = d.Mesh.RWG;
        g = d.Geom;
        geometry = pecSupport([g.x g.y g.z], d.Mesh.tri, t);
        [pairs, ~, group] = unique(a.TrianglesPerBlock(t(:, 5:6)), 'rows');
        centre = round(g.Ports(pairs(:, 1), 1:2) / 0.0625);
        assert(max(abs(g.Ports(pairs(:, 1), 1:2) - centre * 0.0625), [], 'all') < 1e-12);
        shape = zeros(size(centre, 1), 1);
        members = cell(size(shape));
        samples = {};
        for j = 1:numel(shape)
            ids = find(group == j);
            rel = geometry(ids, 1:24) - repmat([centre(j, :) * 0.0625 0], 1, 8);
            [pattern, order] = sortrows(round(rel * 1e12));
            members{j} = ids(order);
            id = find(cellfun(@(s) isequal(s, pattern), samples), 1);
            if isempty(id)
                samples{end + 1} = pattern;
                id = numel(samples);
            end
            shape(j) = id;
        end
        values = cell(numel(samples), numel(samples), 33, 33);
        used = 0; head = 1; last = 0; queue = zeros(1, 1000);
        k = Const.k; eta = Const.Omega * Const.Mu / k;
        key = Const.ProjectPath;
        fprintf('Using %d distinct signed RWG group geometries in RAM.\n', numel(samples));
    end
    left = unique(group(rows)); right = unique(group(cols));
    ri = zeros(size(group)); ci = ri;
    ri(rows) = 1:numel(rows); ci(cols) = 1:numel(cols);
    Z = complex(zeros(numel(rows), numel(cols)));
    for b = right(:).'
        jj = ci(members{b});
        keepCol = jj > 0;
        for a = left(:).'
            ii = ri(members{a});
            keepRow = ii > 0;
            offset = centre(a, :) - centre(b, :) + 17;
            id = sub2ind(size(values), shape(a), shape(b), offset(1), offset(2));
            if isempty(values{id})
                v = pecTile(geometry(members{a}, :), geometry(members{b}, :), k, eta, false, reciprocalQuadrature());
                assert(all(isfinite(v), 'all'), 'Nonfinite PEC impedance.');
                % Bound the cache to 768 MiB. No dense matrix goes to disk.
                while used + numel(v) > 48 * 2^20
                    old = queue(head); head = head + 1;
                    used = used - numel(values{old});
                    values{old} = [];
                end
                values{id} = v;
                last = last + 1; queue(last) = id;
                used = used + numel(v);
            end
            Z(ii(keepRow), jj(keepCol)) = values{id}(keepRow, keepCol);
        end
    end
end
