function blocks = readBlockBuffer(buffer, plan)
    % READBLOCKBUFFER Decode the upper and optional independent lower blocks.
    [dims, slots] = blockBufferLayout(plan);
    stream = buffer.CreateViewStream(int64(0), int64(plan.BufferBytes));
    closeStream = onCleanup(@() stream.Dispose());
    reader = System.IO.BinaryReader(stream);
    closeReader = onCleanup(@() reader.Dispose());
    bytes = plan.BufferBytes - 8;
    assert(double(reader.ReadInt64()) == bytes, 'Incomplete reduced matrix transfer.');
    raw = uint8(reader.ReadBytes(int32(bytes)));
    assert(numel(raw) == bytes, 'Short reduced matrix transfer.');
    values = typecast(raw(:), 'double');
    assert(all(isfinite(values)), 'Nonfinite reduced impedance.');
    blocks = cell(size(plan.Pairs, 2), 1 + plan.BothPasses);
    first = 1;
    for id = 1:numel(slots)
        last = first + 2 * prod(dims(:, id)) - 1;
        block = complex(values(first:2:last), values(first + 1:2:last));
        blocks{slots(id)} = reshape(block, dims(:, id).');
        first = last + 1;
    end
    assert(first == numel(values) + 1, 'Invalid reduced matrix dimensions.');
end
