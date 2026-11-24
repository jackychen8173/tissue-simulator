//
// Filename     : patpd.h
// Description  : Port of the VirtualLeaf PATPD model (PIN + plasmodesmata auxin transport)
//                used by Holloway, Eiriksson & Wenzel (2025), Front. Plant Sci. 16:1621815.
//
#ifndef PATPD_H
#define PATPD_H

#include <cmath>

#include "baseReaction.h"
#include "tissue.h"

namespace VirtualLeaf {

///
/// @brief The VirtualLeaf PATPD model (auxin, PIN and plasmodesmata) in one reaction.
///
/// This is a line-by-line port of the chemistry in the VirtualLeaf plugin
/// src/Models/PATPD/PATPD.cpp (CelltoCellTransport, WallDynamics, CellDynamics and
/// PINflux). Parameter names and their order follow the VirtualLeaf parameter
/// dialog so values can be copied across directly. Growth is not part of this
/// reaction; VirtualLeaf grows cells by target area, which this simulator does not have.
///
/// "Boundary" cells are cells that share a wall with the background (VirtualLeaf's
/// AtBoundaryP()). They are recomputed on every call, so they follow growth and division.
///
/// For every wall between two cells i (cell1) and j (cell2):
///
/// @f[ \phi_{ij} = D D_{ij} (A_i - A_j) + T P_{ij} \frac{A_i}{k_a + A_i} - T P_{ji} \frac{A_j}{k_a + A_j} @f]
///
/// is the net auxin flux from i to j (PD + PIN). T is divided by c when exactly one of
/// the two cells is a boundary cell.
///
/// Auxin:
/// @f[ \frac{dA_i}{dt} = -\sum_j \phi_{ij} + \text{production} - \text{aux1decay}\,A_i @f]
/// with production = aux1prod Z_i in boundary cells where Z_i > f, aux1prodmeso in
/// interior cells. Boundary cells also get dZ/dt = aux_cons.
///
/// Plasmodesmata (only while D_ij < k2_ceiling, VirtualLeaf's k[2]):
/// @f[ \frac{dD_{ij}}{dt} = \text{van3prod}\,|\phi_{ij}|^2 + \text{van3autokat}\,|\phi_{ij}|
///     + \text{van3sat} + \text{sam\_auxin}\,\frac{A_i + A_j}{2} - \text{k2van3}\,D_{ij} @f]
///
/// Cytoplasmic PIN:
/// @f[ \frac{dP_i}{dt} = \text{pin\_prod}\,A_i - \text{pin\_breakdown}\,P_i - \sum_j \frac{dP_{ij}}{dt} @f]
///
/// Membrane PIN on the face of i towards j:
/// @f[ \frac{dP_{ij}}{dt} = k_1 P_i \frac{r A_j / (k_r + A_j)}{k_m + P_i}
///     + [\phi_{ij} > 0] \frac{P_i}{k_{ap} + P_i} (e \phi_{ij}^2 + d \phi_{ij}) + k_3 - k_2 P_{ij} @f]
///
/// On a wall between two boundary cells of different cell type, dD_ij/dt = 0 and
/// dP_ij/dt = 0 (VirtualLeaf freezes these walls). Between two boundary cells of the
/// same type, k_3 is not added (as in VirtualLeaf).
///
/// Sink cells (cell type == sink_type, if sink_type >= 0) get
/// + leaf_tip_source - sam_auxin_breakdown A and - pin_breakdown_internal P.
/// VirtualLeaf applies this per sink wall; here it is applied once per sink cell.
///
/// abs_mode: 0 = real absolute value (std::fabs). 1 = whole-number absolute value, as
/// happens if VirtualLeaf's unqualified abs(double) resolves to int abs() (|phi| < 1 becomes 0).
///
/// In a model file:
/// @verbatim
/// VirtualLeaf::PATPD 31 2 4 3
/// D transport c ka leaf_tip_source sam_auxin_breakdown pin_breakdown_internal
/// van3prod van3autokat van3sat sam_auxin k2van3 k2_ceiling
/// aux1prod aux1prodmeso aux1decay aux_cons f
/// pin_prod pin_breakdown
/// k1 r kr km kap e d k2 k3
/// abs_mode sink_type
/// A_index P_index Z_index type_index        (cell variables)
/// Pij_index Dij_index Dij_mirror_index      (wall variables; Pij_index+1 holds Pji;
///                                            Dij_mirror_index is optional)
/// @endverbatim
///
class PATPD : public BaseReaction {
   public:
    PATPD(std::vector<double> &paraValue,
          std::vector<std::vector<size_t> > &indValue);

    void derivs(Tissue &T,
                DataMatrix &cellData,
                DataMatrix &wallData,
                DataMatrix &vertexData,
                DataMatrix &cellDerivs,
                DataMatrix &wallDerivs,
                DataMatrix &vertexDerivs);
};

}  // namespace VirtualLeaf

#endif
