function [Const, CBFM] = RunPreProcessor(Geom, Mesh, Const, ExcitationField, CBFM, Array)

    Const.Mu = 4 * pi * 1E-7 * Const.Mur;
    Const.Epsilon = 1 / (36 * pi * 1e9) * Const.Epsilonr;
    Const.Omega = 2 * pi * Const.Freq;
    Const.k = Const.Omega * sqrt(Const.Mu * Const.Epsilon);

    % try
    % ======================= Some pre checks =========
    if isempty(Array.SubarrayOffsetPositions) || Array.MLCBFM
        % Don't use symmetry in the perturbation approach or MLCBFM with subarrays
        CBFM.UseSymmetryImpedanceMatrix = true;
    else
        CBFM.UseSymmetryImpedanceMatrix = false;
    end
    if ~Const.CBFMethod && Array.MLCBFM
        Display(Const, ' ');
        Display(Const, 'Error: Multi-Level CBFM selected, however, CBFM itself has not been selected. Simulation stopped.');
        Display(Const, ' ');
        error('CBFM:Configuration', 'Invalid simulation settings. See SimOutput.log.');
    end
    % if plain MoM and on transmit
    if ~Const.CBFMethod && ~isempty(ExcitationField.Vin) && isempty(Array.SubarrayOffsetPositions)
        if size(ExcitationField.Vin, 2) ~= size(Geom.Ports, 1)
            Display(Const, ' ');
            Display(Const, 'Error: size excitation vector does not correspond to the number of ports. Simulation stopped.');
            Display(Const, ' ');
            error('CBFM:Configuration', 'Invalid simulation settings. See SimOutput.log.');
        end
    end

    if Const.CBFMethod
        if Array.MLCBFM
            Display(Const, ' ');
            Display(Const, 'Performing a Multi-Level CBFM analysis...');
            Display(Const, ' ');
        elseif isempty(Array.SubarrayOffsetPositions)
            Display(Const, ' ');
            Display(Const, 'Performing a single-level CBFM analysis...');
            Display(Const, ' ');
        else
            Display(Const, ' ');
            Display(Const, 'Performing a perturbed infinite-array approach using a single-level CBFM analysis...');
            Display(Const, ' ');
        end
    elseif isempty(Array.SubarrayOffsetPositions)
        Display(Const, ' ');
        Display(Const, 'Performing a plain Method of Moment (MoM) analysis...');
        Display(Const, ' ');
    else
        Display(Const, ' ');
        Display(Const, 'Performing a perturbed infinite-array approach using a plain Method of Moment (MoM) analysis...');
        Display(Const, ' ');
    end

    RWGTest = 0;
    % =======================

    if Const.RunPreProcessor
        Display(Const, 'Generating and meshing geometry...');
        if Const.CBFMethod
            tic;
            CBFM = AnalyzeBlockStructureAndSymmetry(CBFM, Array, Const.ProjectPath, Const.OutputDirName);
            MeshBlocks(CBFM, Const, Geom);
            [Geom, Mesh] = BuildMeshEntireStructure(CBFM, Const);
            % If CBFM approach and on transmit
            if ~isempty(CBFM.ExcitationField.Vin) && isempty(Array.SubarrayOffsetPositions)
                if size(CBFM.ExcitationField.Vin, 2) ~= size(Geom.Ports, 1)
                    Display(Const, ' ');
                    Display(Const, 'Error: size excitation vector does not correspond to the number of ports. Simulation stopped.');
                    Display(Const, ' ');
                    error('CBFM:Configuration', 'Invalid simulation settings. See SimOutput.log.');
                end
            end
            ElapsedTime = toc;
            Display(Const, ' ');
            Display(Const, ['Time for generating the mesh is '...
                            num2str(floor(ElapsedTime / 60)) ' minutes and '...
                            num2str(round(ElapsedTime - floor(ElapsedTime / 60) * 60)) ' seconds']);
        else
            [Mesh, Geom] = MeshGeometry(Mesh, Geom, Const);
            Mesh = BuildListOfRWG(Const, Mesh, Geom);
            Display(Const, ' ');
        end
        [Mesh, Geom] = DefinePortPolarityUniquely(Mesh, Geom);
        if ~isempty(Array.SubarrayOffsetPositions) % If MLCBFM or perturbation approach
            cd(Const.ProjectPath);
            cd(Const.OutputDirName);
            save('MeshOfUnitBlock.mat', 'Geom', 'Mesh');
            cd(Const.ProjectPath);
            % If perturbation approach (MoM) and on transmit
            if ~Array.MLCBFM && ~Const.CBFMethod && ~isempty(ExcitationField.Vin)
                if size(ExcitationField.Vin, 2) ~= size(Geom.Ports, 1)
                    Display(Const, ' ');
                    Display(Const, 'Error: size excitation vector does not correspond to the number of ports within the unit cell. Simulation stopped.');
                    Display(Const, ' ');
                    error('CBFM:Configuration', 'Invalid simulation settings. See SimOutput.log.');
                end
                % If perturbation approach (CBFM) and on transmit
            elseif ~Array.MLCBFM && Const.CBFMethod && ~isempty(CBFM.ExcitationField.Vin)
                if size(CBFM.ExcitationField.Vin, 2) ~= size(Geom.Ports, 1)
                    Display(Const, ' ');
                    Display(Const, 'Error: size excitation vector does not correspond to the number of ports within the unit cell. Simulation stopped.');
                    Display(Const, ' ');
                    error('CBFM:Configuration', 'Invalid simulation settings. See SimOutput.log.');
                end

            end
            [Mesh, Geom] = DuplicateMeshforSubarrays(Mesh, Geom, Array, Const);
            if Array.MLCBFM && ~isempty(CBFM.ExcitationField.Vin) % If MLCBFM approach and on transmit
                if size(CBFM.ExcitationField.Vin, 2) ~= size(Geom.Ports, 1)
                    Display(Const, ' ');
                    Display(Const, 'Error: size excitation vector does not correspond to the number of ports. Simulation stopped.');
                    Display(Const, ' ');
                    error('CBFM:Configuration', 'Invalid simulation settings. See SimOutput.log.');
                end
            end
        end
        cd(Const.ProjectPath);
        cd(Const.OutputDirName);
        save('MeshOfEntireStructure.mat', 'Geom', 'Mesh', 'Array');
        cd(Const.ProjectPath);
    end

    if Const.ShowMeshedGeometry == true
        cd(Const.ProjectPath);
        cd(Const.OutputDirName);
        load('MeshOfEntireStructure.mat', 'Geom', 'Mesh');
        cd(Const.ProjectPath);
        figure;
        ShowMeshedGeometry(Geom, Mesh);
        if RWGTest
            MeshDiagnosis(Geom, Mesh);
        end
        Display(Const, ['Total number of RWG basis functions: ' num2str(size(Mesh.RWG, 1))]);
    end
    % catch
    %     Display(Const,' ');
    %     Display(Const,'Info: an error has been issued in RunPrePreprocessor.m');
    %     Display(Const,' ');
    %     Const.RunPreProcessor=0;
    %     Const.ShowMeshedGeometry=0;
    %     Const.RunEngine=0;
    %     Const.RunPostProcessor=0;
    % end

    return
