//
// Filename     : patpd.cc
// Description  : Port of the VirtualLeaf PATPD model (see patpd.h)
//
#include "patpd.h"

#include <cstdlib>
#include <iostream>

namespace VirtualLeaf {

namespace {
// Parameter positions, in VirtualLeaf parameter-dialog order.
enum Par {
    pD = 0, pTransport, pC, pKa, pLeafTipSource, pSamAuxinBreakdown, pPinBreakdownInternal,
    pVan3prod, pVan3autokat, pVan3sat, pSamAuxin, pK2van3, pK2Ceiling,
    pAux1prod, pAux1prodmeso, pAux1decay, pAuxCons, pF,
    pPinProd, pPinBreakdown,
    pK1, pR, pKr, pKm, pKap, pE, pDlin, pK2, pK3,
    pAbsMode, pSinkType,
    NUM_PAR
};

const char *parNames[NUM_PAR] = {
    "D", "transport", "c", "ka", "leaf_tip_source", "sam_auxin_breakdown", "pin_breakdown_internal",
    "van3prod", "van3autokat", "van3sat", "sam_auxin", "k2van3", "k2_ceiling",
    "aux1prod", "aux1prodmeso", "aux1decay", "aux_cons", "f",
    "pin_prod", "pin_breakdown",
    "k1", "r", "kr", "km", "kap", "e", "d", "k2", "k3",
    "abs_mode", "sink_type"};
}  // namespace

PATPD::PATPD(std::vector<double> &paraValue,
             std::vector<std::vector<size_t> > &indValue) {
    if (paraValue.size() != NUM_PAR) {
        std::cerr << "VirtualLeaf::PATPD::PATPD() " << NUM_PAR << " parameters used, in this order:" << std::endl;
        for (size_t k = 0; k < NUM_PAR; ++k)
            std::cerr << "  " << k << " " << parNames[k] << std::endl;
        exit(EXIT_FAILURE);
    }
    if (indValue.size() != 2 || indValue[0].size() != 4 ||
        (indValue[1].size() != 2 && indValue[1].size() != 3)) {
        std::cerr << "VirtualLeaf::PATPD::PATPD() "
                  << "Two levels of variable indices: "
                  << "level 0 = A P Z type (cell variables), "
                  << "level 1 = Pij Dij [Dij_mirror] (wall variables; Pij+1 holds Pji)." << std::endl;
        exit(EXIT_FAILURE);
    }
    setId("VirtualLeaf::PATPD");
    setParameter(paraValue);
    setVariableIndex(indValue);

    std::vector<std::string> tmp(numParameter());
    for (size_t k = 0; k < NUM_PAR; ++k) tmp[k] = parNames[k];
    setParameterId(tmp);
}

void PATPD::derivs(Tissue &T,
                   DataMatrix &cellData,
                   DataMatrix &wallData,
                   DataMatrix &vertexData,
                   DataMatrix &cellDerivs,
                   DataMatrix &wallDerivs,
                   DataMatrix &vertexDerivs) {
    const size_t numCells = T.numCell();
    const size_t numWalls = T.numWall();

    const size_t aI = variableIndex(0, 0);   // auxin
    const size_t pI = variableIndex(0, 1);   // cytoplasmic PIN
    const size_t zI = variableIndex(0, 2);   // precursor Z (VirtualLeaf chemical 2)
    const size_t tI = variableIndex(0, 3);   // cell type
    const size_t pwI = variableIndex(1, 0);  // PIN on cell1 face; pwI+1 = PIN on cell2 face
    const size_t dI = variableIndex(1, 1);   // plasmodesmata Dij
    const bool hasMirror = numVariableIndex(1) > 2;
    const size_t dmI = hasMirror ? variableIndex(1, 2) : 0;

    const double D = parameter(pD);
    const double transport = parameter(pTransport);
    const double c = parameter(pC);
    const double ka = parameter(pKa);
    const double leafTipSource = parameter(pLeafTipSource);
    const double samAuxinBreakdown = parameter(pSamAuxinBreakdown);
    const double pinBreakdownInternal = parameter(pPinBreakdownInternal);
    const double van3prod = parameter(pVan3prod);
    const double van3autokat = parameter(pVan3autokat);
    const double van3sat = parameter(pVan3sat);
    const double samAuxin = parameter(pSamAuxin);
    const double k2van3 = parameter(pK2van3);
    const double k2Ceiling = parameter(pK2Ceiling);
    const double aux1prod = parameter(pAux1prod);
    const double aux1prodmeso = parameter(pAux1prodmeso);
    const double aux1decay = parameter(pAux1decay);
    const double auxCons = parameter(pAuxCons);
    const double f = parameter(pF);
    const double pinProd = parameter(pPinProd);
    const double pinBreakdown = parameter(pPinBreakdown);
    const double k1 = parameter(pK1);
    const double r = parameter(pR);
    const double kr = parameter(pKr);
    const double km = parameter(pKm);
    const double kap = parameter(pKap);
    const double e = parameter(pE);
    const double d = parameter(pDlin);
    const double k2 = parameter(pK2);
    const double k3 = parameter(pK3);
    const bool intAbs = parameter(pAbsMode) > 0.5;
    const double sinkType = parameter(pSinkType);

    // Boundary cells: cells sharing a wall with the background (VirtualLeaf AtBoundaryP()).
    std::vector<char> atBoundary(numCells, 0);
    for (size_t w = 0; w < numWalls; ++w) {
        const Wall &wall = T.wall(w);
        if (wall.cell1() == T.background() && wall.cell2() != T.background())
            atBoundary[wall.cell2()->index()] = 1;
        else if (wall.cell2() == T.background() && wall.cell1() != T.background())
            atBoundary[wall.cell1()->index()] = 1;
    }

    // --- CellDynamics (+ sink part of CelltoCellTransport) ---
    for (size_t i = 0; i < numCells; ++i) {
        const double A = cellData[i][aI];
        const double P = cellData[i][pI];
        const double Z = cellData[i][zI];
        if (atBoundary[i]) {
            if (Z > f)
                cellDerivs[i][aI] += aux1prod * Z - aux1decay * A;
            else
                cellDerivs[i][aI] -= aux1decay * A;
            cellDerivs[i][zI] += auxCons;
        } else {
            cellDerivs[i][aI] += aux1prodmeso - aux1decay * A;
        }
        cellDerivs[i][pI] += pinProd * A - pinBreakdown * P;

        if (sinkType >= 0.0 && std::fabs(cellData[i][tI] - sinkType) < 0.5) {
            cellDerivs[i][aI] += leafTipSource - samAuxinBreakdown * A;
            cellDerivs[i][pI] -= pinBreakdownInternal * P;
        }
    }

    // PIN allocation to one face of a wall (VirtualLeaf PATPD::PINflux).
    // phi is the signed net flux from this cell to the adjacent cell.
    auto pinFlux = [&](double Pthis, double Aadj, double phi, double pinFace,
                       bool bothBoundary, bool sameType) {
        double wtf = 0.0;
        if (phi > 0.0)
            wtf = (Pthis / (kap + Pthis)) * (e * phi * phi + d * phi);
        const double receptor = Aadj * r / (kr + Aadj);
        const double utg = k1 * Pthis * receptor / (km + Pthis);
        if (bothBoundary)
            return sameType ? utg + wtf - k2 * pinFace : 0.0;
        return utg + wtf + k3 - k2 * pinFace;
    };

    // --- CelltoCellTransport + WallDynamics ---
    for (size_t w = 0; w < numWalls; ++w) {
        const Wall &wall = T.wall(w);
        if (wall.cell1() == T.background() || wall.cell2() == T.background())
            continue;
        const size_t wI = wall.index();
        const size_t i = wall.cell1()->index();
        const size_t j = wall.cell2()->index();

        const double Ai = cellData[i][aI], Aj = cellData[j][aI];
        const double Pi = cellData[i][pI], Pj = cellData[j][pI];
        const double Pij = wallData[wI][pwI], Pji = wallData[wI][pwI + 1];
        const double Dij = wallData[wI][dI];

        const bool bi = atBoundary[i], bj = atBoundary[j];
        const bool bothBoundary = bi && bj;
        const bool sameType = std::fabs(cellData[i][tI] - cellData[j][tI]) < 0.5;

        double Tw = transport;
        if (bi != bj) Tw /= c;

        // Net auxin flux i -> j: PD diffusion + PIN efflux each way.
        const double pdFlux = D * Dij * (Ai - Aj);
        const double trans12 = Tw * Pij * Ai / (ka + Ai);
        const double trans21 = Tw * Pji * Aj / (ka + Aj);
        const double phi12 = pdFlux + trans12 - trans21;

        cellDerivs[i][aI] -= phi12;
        cellDerivs[j][aI] += phi12;

        // Plasmodesmata.
        double phiAbs = std::fabs(phi12);
        if (intAbs) phiAbs = std::floor(phiAbs);
        double pdNet = 0.0;
        if (Dij < k2Ceiling) {
            pdNet = van3prod * phiAbs * phiAbs + van3autokat * phiAbs + van3sat +
                    samAuxin * 0.5 * (Ai + Aj) - k2van3 * Dij;
            if (bothBoundary && !sameType) pdNet = 0.0;
        }
        wallDerivs[wI][dI] += pdNet;
        if (hasMirror) wallDerivs[wI][dmI] += pdNet;

        // Membrane PIN on each face; taken from that cell's cytoplasmic pool.
        const double pin12 = pinFlux(Pi, Aj, phi12, Pij, bothBoundary, sameType);
        const double pin21 = pinFlux(Pj, Ai, -phi12, Pji, bothBoundary, sameType);
        wallDerivs[wI][pwI] += pin12;
        wallDerivs[wI][pwI + 1] += pin21;
        cellDerivs[i][pI] -= pin12;
        cellDerivs[j][pI] -= pin21;
    }
}

}  // namespace VirtualLeaf
