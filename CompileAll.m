function CompileAll
    % COMPILEALL Build the standalone programs and PEC MEX module for Windows MATLAB.
    % Open this file in MATLAB and click Run. No project paths need editing.
    % Install MATLAB Support for MinGW-w64 C/C++ Compiler from Add-Ons first.

    assert(strcmp(computer('arch'), 'win64'), 'This build targets 64-bit Windows MATLAB.');
    root = fileparts(mfilename('fullpath'));
    toolchain = findMinGW();
    compiler = fullfile(toolchain, 'bin', 'g++.exe');
    include = fullfile(matlabroot, 'extern', 'include');
    libs = fullfile(matlabroot, 'extern', 'lib', 'win64', 'mingw64');
    assert(isfile(fullfile(libs, 'libmat.lib')), 'Missing MATLAB libraries in %s.', libs);

    % Use the compiler belonging to this installation for the duration of the build.
    previous = getenv('PATH');
    cleanup = onCleanup(@() setenv('PATH', previous));
    setenv('PATH', [fileparts(compiler) pathsep previous]);
    output = fullfile(root, 'bin');
    if ~isfolder(output)
        mkdir(output);
    end

    % Compile the OpenMoM integration routines as C, using the same toolchain.
    cc = fullfile(toolchain, 'bin', 'gcc.exe');
    source = fullfile(root, 'src', 'buildmomblock', 'OpenMoM.c');
    object = fullfile(output, 'OpenMoM.o');
    command = sprintf('"%s" -std=c11 -O3 -c "%s" -o "%s"', cc, source, object);
    [status, message] = system(command, '-echo');
    assert(status == 0 && isfile(object), 'OpenMoM EFIE build failed. %s', message);

    for target = {'buildmomblock', 'recursivemapping'}
        name = target{1};
        files = dir(fullfile(root, 'src', name, '*.cpp'));
        assert(~isempty(files), 'Missing C++ sources for %s.', name);
        sources = cell(1, numel(files));
        for k = 1:numel(files)
            sources{k} = ['"' fullfile(files(k).folder, files(k).name) '"'];
        end
        if strcmp(name, 'buildmomblock')
            sources{end + 1} = ['"' object '"'];
        end
        program = fullfile(output, [name '_win64.exe']);
        command = sprintf(['"%s" -std=c++14 -O2 -static-libgcc -static-libstdc++ ' ...
                           '-I"%s" %s -L"%s" -l:libmat.lib -l:libmx.lib -l:libmex.lib -o "%s"'], ...
                          compiler, include, strjoin(sources, ' '), libs, program);
        fprintf('Building %s ...\n', name);
        [status, message] = system(command, '-echo');
        if status ~= 0 || ~isfile(program)
            error('CBFM:BuildFailed', 'Failed to build %s.\n%s', name, message);
        end
    end
    % Build the interleaved-complex MATLAB interface to the same EFIE kernel.
    clear pecTile
    api = fullfile(output, 'mexapi.o');
    versionFile = fullfile(matlabroot, 'extern', 'version', 'c_mexapi_version.c');
    flags = '-DMATLAB_MEX_FILE -DMATLAB_DEFAULT_RELEASE=R2018a';
    command = sprintf('"%s" %s -I"%s" -c "%s" -o "%s"', cc, flags, include, versionFile, api);
    [status, message] = system(command, '-echo');
    assert(status == 0, 'MEX version check failed. %s', message);
    target = fullfile(output, ['pecTile.' mexext]);
    interface = fullfile(root, 'src', 'mex', 'pecTile.cpp');
    command = sprintf(['"%s" %s -I"%s" -std=c++14 -O3 -shared -static ' ...
                       '-static-libgcc -static-libstdc++ "%s" "%s" "%s" -L"%s" ' ...
                       '-l:libmex.lib -l:libmx.lib -o "%s"'], ...
                      compiler, flags, include, interface, api, object, libs, target);
    [status, message] = system(command, '-echo');
    assert(status == 0 && isfile(target), 'PEC tile build failed. %s', message);
    fprintf('Build complete. Use run_cbfm to select an example.\n');
end

function location = findMinGW()
    candidates = {getenv('MW_MINGW64_LOC'), ...
                  fullfile(getenv('ProgramData'), 'MATLAB', 'SupportPackages', ...
                           ['R' version('-release')], '3P.instrset', 'mingw_w64.instrset')};
    config = mex.getCompilerConfigurations('C++', 'Selected');
    if ~isempty(config)
        candidates{end + 1} = config(1).Location;
    end
    for k = 1:numel(candidates)
        location = candidates{k};
        if ~isempty(location) && isfile(fullfile(location, 'bin', 'g++.exe'))
            return
        end
    end
    error('CBFM:NoCompiler', ['Install MATLAB Support for MinGW-w64 C/C++ Compiler in Add-Ons. ' ...
                              'Then run mex -setup C++ and select MinGW-w64.']);
end
