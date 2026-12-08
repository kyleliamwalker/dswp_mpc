function varargout = export_graph(varargin)
    %EXPORT_GRAPH 
    %
    %  char = EXPORT_GRAPH({SX} expressions, struct opts)
    %  char = EXPORT_GRAPH(SX expression, struct opts)
    %  char = EXPORT_GRAPH(MX expression, struct opts)
    %  char = EXPORT_GRAPH({MX} expressions, struct opts)
    %  EXPORT_GRAPH({SX} expressions, char fname, struct opts)
    %  EXPORT_GRAPH(SX expression, char fname, struct opts)
    %  EXPORT_GRAPH(MX expression, char fname, struct opts)
    %  EXPORT_GRAPH({MX} expressions, char fname, struct opts)
    %
    %
  [varargout{1:nargout}] = casadiMEX(998, varargin{:});
end
