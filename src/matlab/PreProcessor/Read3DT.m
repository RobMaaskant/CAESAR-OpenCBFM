function polygons = Read3DT(file)
    % READ3DT Import IE3D UNIT 1 vertices in millimetres and return metres.
    [fid, reason] = fopen(file, 'rt');
    if fid < 0
        error('CBFM:Geometry', 'Cannot read %s. %s', file, reason);
    end
    closer = onCleanup(@() fclose(fid));
    fgetl(fid);
    assert(strcmp(strtrim(fgetl(fid)), 'UNIT 1'), 'Expected UNIT 1 in %s.', file);
    parts = {};
    line = fgetl(fid);
    while ischar(line)
        count = sscanf(line, 'POLYGON %d', 1);
        assert(isscalar(count) && count >= 3, 'Invalid polygon header in %s.', file);
        vertices = zeros(count, 4);
        for k = 1:count
            point = sscanf(fgetl(fid), '%f');
            assert(numel(point) == 3 && all(isfinite(point)), 'Invalid 3DT vertex.');
            vertices(k, :) = [point.' / 1000, numel(parts) + 1];
        end
        parts{end + 1} = vertices; %#ok<AGROW>
        line = fgetl(fid);
    end
    polygons = vertcat(parts{:});
end
