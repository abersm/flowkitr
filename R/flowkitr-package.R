#' flowkitr: Flow cytometry analysis in R, modeled on FlowKit
#'
#' An R implementation of the Python package FlowKit. Main entry points:
#' * [Sample]: read and process FCS files
#' * [Matrix], [SpectralMatrix]: compensation
#' * Transforms: [LinearTransform], [LogTransform], [LogicleTransform], [HyperlogTransform], [AsinhTransform], [RatioTransform], [WSPLogTransform], [WSPBiexTransform]
#' * Gates: [RectangleGate], [PolygonGate], [EllipsoidGate], [QuadrantGate], [BooleanGate]
#' * [GatingStrategy], [GatingResults], [Session], [Workspace]
#' * I/O: [parse_gating_xml], [export_gatingml], [parse_wsp], [export_flowjo_wsp]
#' @keywords internal
#' @useDynLib flowkitr, .registration = TRUE
#' @importFrom tools file_ext
"_PACKAGE"

utils::globalVariables(".data")
