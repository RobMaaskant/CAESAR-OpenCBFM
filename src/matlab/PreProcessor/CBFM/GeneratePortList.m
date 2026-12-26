function Ports = GeneratePortList(CBFM)

    Ports = [];
    NumberOfBlockTypes = size(CBFM.Block, 2);
    for BlockType = 1:NumberOfBlockTypes
        for BlockNo = 1:size(CBFM.Block(BlockType).BlockArrayPositions, 1)
            if ~isempty(CBFM.Block(BlockType).Ports)
                Ports = [Ports; [CBFM.Block(BlockType).Ports(:, 1) + ...
                                 CBFM.Block(BlockType).BlockArrayPositions(BlockNo, 1) ...
                                 CBFM.Block(BlockType).Ports(:, 2) + ...
                                 CBFM.Block(BlockType).BlockArrayPositions(BlockNo, 2) ...
                                 CBFM.Block(BlockType).Ports(:, 3) + ...
                                 CBFM.Block(BlockType).BlockArrayPositions(BlockNo, 3)]];
            end
        end
    end

    return
