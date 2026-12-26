function [Geom, Mesh, GeomPointSources, MeshPointSources, ImpedanceTriangleTaper, GlobalRWGIndex] = ...
    ExtractBlockForGeneratingPrimaryCBFs(FreqCount, BlockNo, CBFM, Const, CBFBlocks)

    [Mesh, Geom, GlobalRWGIndex] = ExtractBlockForGeneratingCBFs(Const, CBFBlocks(BlockNo));
    ImpedanceTriangleTaper = ComputeTaperProfileTriangles(CBFBlocks(BlockNo), Mesh, Geom, CBFM.Radius, ...
                                                          CBFM.ImpedanceCosRollOffExponent, Const.ProjectPath);
    [Mesh, Geom, ImpedanceTriangleTaper, GlobalRWGIndex] = ...
        RemoveTrianglesWithZeroTaper(ImpedanceTriangleTaper, Mesh, Geom, GlobalRWGIndex);
    Mesh.Zs = ComputeSurfaceImpedance(Const, Mesh, FreqCount, ImpedanceTriangleTaper);
    if CBFM.ResolutionPointSources
        [GeomPointSources, MeshPointSources] = PositionPointSourcesAroundDomain(Geom, Mesh, ...
                                                                                CBFM.ResolutionPointSources);
    else
        GeomPointSources = [];
        MeshPointSources = [];
    end
    RWGTest = false;
    if CBFM.ShowCBFBlocks
        figure;
        hold on;
        ShowMeshedGeometry(Geom, Mesh);
        if CBFM.ResolutionPointSources
            ShowMeshedGeometry(GeomPointSources, MeshPointSources, [0.7 0.7 0.7]);
        end
        if RWGTest
            MeshDiagnosis(Geom, Mesh);
        end
        title(['Geometry of block ' num2str(BlockNo) ' for generating CBFs, this block has ' num2str(size(Mesh.RWG, 1)) ' RWGs'], 'FontSize', 12, 'FontWeight', 'bold');
    end
    if CBFM.PlotImpedanceCosTaperFunction
        PlotTaperFunction(Geom, Mesh, ImpedanceTriangleTaper, ...
                          'Taper Profile for the Conductivity and the Plane Wave Spectrum');
    end

    return
