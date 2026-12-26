function [dims, slots] = blockBufferLayout(plan)
    % BLOCKBUFFERLAYOUT Map the worker stream to one or two columns of blocks.
    %   The lower pass reverses the dimensions and skips self interactions.
    ranks = cellfun(@(b) size(b, 2), plan.Basis);
    dims = reshape(ranks(plan.Type(plan.Pairs(1:2, :))), 2, []);
    n = size(dims, 2);
    slots = 1:n;
    if plan.BothPasses
        offDiagonal = find(plan.Pairs(1, :) ~= plan.Pairs(2, :));
        dims = [dims, dims([2 1], offDiagonal)];
        slots = [slots, n + offDiagonal];
    end
end
