function PolPlot(Theta, Phi, Gain, Type, Labels, ContourColor, NoLabels)
    %
    % Function to make a 2D polar plot of radiation patterns.
    %
    % Format: polplot(Theta,Phi,Gain,Type,Labels,ContourColor,NoLabels)
    %
    % Input:
    %
    %   Theta:        Angles in Theta direction (degrees)
    %   Phi:          Angles in Phi direction (degrees)
    %   Gain:         Gain of the antenna (Theta x Phi matrix)
    %   Type:         'contour' for contour plot, 'color' for colorplot
    %   Labels:       if plot is a contourplot: row vector containing the labels,
    %                 if plot is a colorplot: vector containing the minimum and
    %                 maximum value to be plotted ([min max])
    %   ContourColor: Optional. Specifies the color of the contour lines (same
    %                 format as plot). Omitted if Type is 'Color'
    %   NoLabels:     Optional. 'yes' if no labels must be plotted in a contour plot.
    %                 Otherwise 'no'. Omitted if type is 'Color'
    %
    %
    if nargin <= 5
        ContourColor = '';
        NoLabels = 'no';
    elseif nargin == 6
        NoLabels = 'no';
    end
    if min(size(Theta)) == 1 & min(size(Phi)) == 1
        if size(Theta, 1) == 1
            Theta = Theta';
        end
        if size(Phi, 2) == 1
            Phi = Phi';
        end
        if (length(Theta) ~= size(Gain, 1)) | (length(Phi) ~= size(Gain, 2))
            disp('Size Theta or Phi vector not right.');
            return
        end
        if Theta(end) > 90
            MaxTheta = 180;
        else
            MaxTheta = 90;
        end
        X = Theta ./ MaxTheta * sin(Phi ./ 180 .* pi);
        Y = Theta ./ MaxTheta * cos(Phi ./ 180 .* pi);
    else
        if (size(Theta) ~= size(Gain)) | (size(Phi) ~= size(Gain))
            disp('Size Theta or Phi matrix not right.');
            return
        end
        if Theta(size(Theta, 1), 1) > 90
            MaxTheta = 180;
        else
            MaxTheta = 90;
        end
        X = Theta ./ MaxTheta .* sin(Phi ./ 180 .* pi);
        Y = Theta ./ MaxTheta .* cos(Phi ./ 180 .* pi);
    end
    % figure
    hold on;
    X1 = [];
    Y1 = [];
    for N = 0:1:360
        X1 = [X1 sin(N ./ 180 .* pi)];
        Y1 = [Y1 cos(N ./ 180 .* pi)];
    end
    if isempty(findobj(gcf, 'Userdata', 'WhiteCircle'))
        patch(X1, Y1, [1 1 1], 'UserData', 'WhiteCircle');
    end
    if isempty(findobj(gcf, 'Userdata', 'PhiLines'))
        for N = 0:30:330
            plot([0:0.1:90] ./ 90 .* sin(N ./ 180 .* pi), [0:0.1:90] ./ 90 .* cos(N ./ 180 .* pi), 'k:');
            text(1.1 * sin(N ./ 180 .* pi), 1.1 * cos(N ./ 180 .* pi), num2str(N), ...
                 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'UserData', 'PhiLines');
        end
    end
    if isempty(findobj(gcf, 'Userdata', 'ThetaLines'))
        for N = 0:10:MaxTheta
            plot(N ./ MaxTheta .* sin([0:0.1:360] ./ 180 .* pi), N ./ MaxTheta .* ...
                 cos([0:0.1:360] ./ 180 .* pi), 'k:');
            text(0.02, 0.04 + N ./ MaxTheta, num2str(N), 'UserData', 'ThetaLines');
        end
    end
    set(gca, 'DataAspectRatio', [1 1 1]);
    axis off;
    if strcmp(Type, 'contour')
        if ~isempty(ContourColor)
            [C, h] = contour(X, Y, Gain, Labels, ContourColor);
        else
            [C, h] = contour(X, Y, Gain, Labels);
        end
        if strcmp(NoLabels, 'no')
            clabel(C, h, Labels);
        end
    end
    if strcmp(Type, 'color')
        H = pcolor(X, Y, Gain);
        set(H, 'EdgeColor', 'interp');
        set(H, 'FaceColor', 'interp');
        set(H, 'EdgeAlpha', 0);
    end
    if strcmp(Type, 'maxvalue')
        Temp = round(Gain .* 1e3) ./ 1e3;
        [Rows, Cols] = find(Temp == max(max(Temp)));
        % [Rows,Cols]=find(abs(Gain-max(max(Gain)))<0.0005);
        plot(X(Rows, Cols), Y(Rows, Cols), 'k*');
    end
