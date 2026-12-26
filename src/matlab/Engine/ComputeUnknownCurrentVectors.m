function I = ComputeUnknownCurrentVectors(V, Mat, varargin)

    if nargin == 6
        Tol = varargin{1};
        nMax = varargin{2};
        PlotConvergence = varargin{3};
        ConnectionRWGs = varargin{4};
        if isfield(V, 'Transmit')
            if isempty(V.Transmit)
                I.Transmit = [];
            else
                I.Transmit = zeros(size(V.Transmit));
                for n = 1:size(V.Transmit, 2)
                    I.Transmit(:, n) = ConjugateGradient(Mat, V.Transmit(:, n), Tol, nMax, ...
                                                         PlotConvergence, ConnectionRWGs);
                end
            end
        else
            I.Transmit = [];
        end
        if isfield(V, 'Receive')
            if isempty(V.Receive)
                I.Receive = [];
            else
                I.Receive = zeros(size(V.Receive));
                for n = 1:size(V.Receive, 2)
                    I.Receive(:, n) = ConjugateGradient(Mat, V.Receive(:, n), Tol, nMax, ...
                                                        PlotConvergence, ConnectionRWGs);
                end
            end
        else
            I.Receive = [];
        end
        if isfield(V, 'Yant')
            if isempty(V.Yant)
                I.Yant = [];
            else
                I.Yant = zeros(size(V.Yant));
                for n = 1:size(V.Yant, 2)
                    I.Yant(:, n) = ConjugateGradient(Mat, V.Yant(:, n), Tol, nMax, 0, ConnectionRWGs);
                end
            end
        else
            I.Yant = [];
        end
    else
        if isfield(V, 'Transmit')
            if isempty(V.Transmit)
                I.Transmit = [];
            else
                I.Transmit = Mat * V.Transmit;
            end
        else
            I.Transmit = [];
        end
        if isfield(V, 'Receive')
            if isempty(V.Receive)
                I.Receive = [];
            else
                I.Receive = Mat * V.Receive;
            end
        else
            I.Receive = [];
        end
        if isfield(V, 'Yant')
            if isempty(V.Yant)
                I.Yant = [];
            else
                I.Yant = Mat * V.Yant;
            end
        else
            I.Yant = [];
        end
    end

    return
