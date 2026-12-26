function [Normal, varargout] = NormalOfPolygon(Vertices)

    r1 = Vertices(1, 1:3);
    r2 = Vertices(2, 1:3);
    r3 = Vertices(3, 1:3);
    m = 3;
    Test = TestIfPointsOnLine(r1, r2, r3);
    while Test
        m = m + 1;
        r3 = Vertices(m, 1:3);
        Test = TestIfPointsOnLine(r1, r2, r3);
    end
    ra = r2 - r1;
    rb = r3 - r1;
    if nargout == 1
        Normal = VectorProduct(ra, rb);
        Normal = Normal ./ norm(Normal, 2);
    else
        Normal = VectorProduct(ra, rb);
        Normal = Normal ./ norm(Normal, 2);
        varargout{1} = r1;
        varargout{2} = r2;
        varargout{3} = r3;
    end

    return
