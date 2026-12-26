function enabled = reciprocalQuadrature(settings)
    % Production uses reciprocal integration. Only benchmark drivers opt out.
    enabled = ~strcmp(getenv('OPENCBFM_QUADRATURE'), 'benchmark');
    if nargin && isfield(settings, 'ReciprocalQuadrature')
        enabled = settings.ReciprocalQuadrature;
    end
end
