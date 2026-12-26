function Z = levelOneBlock(blocks, folder, id)
    % LEVELONEBLOCK Use the same first-level matrix for training and projection.
    if isempty(blocks)
        file = fullfile(folder, sprintf('ZMoMReduced1_%d.mat', id));
        data = load(file, 'ZMoMReduced');
        Z = data.ZMoMReduced;
    else
        Z = blocks{id};
    end
end
