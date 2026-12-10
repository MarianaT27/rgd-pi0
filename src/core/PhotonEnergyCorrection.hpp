#pragma once

/// \file PhotonEnergyCorrection.hpp
/// \brief Data-driven photon energy correction from the pi0 mass, by calorimeter category and pair
///        sector topology (CLAS notes 2006-015 and 2013-004), v1.3.0.
///
/// corr(E) = a + b/E + c/E^2 = E_measured / E_true, E = the photon's MEASURED (uncorrected) energy
/// in GeV. The correction is E_corrected = E_measured / corr(E_measured): the momentum vector is
/// scaled by 1/corr(E), so the direction (and g_e_gamma_deg) does not change.
///
/// v1.3.0: one (a, b, c) per target, torus polarity, calorimeter category of the PHOTON (PCAL only:
/// no ECIN and no ECOUT energy; PCAL+ECAL otherwise) and sector topology of the PAIR (both photons in
/// the same PCAL sector, or not). From cuts.json /polarities/<polarity>/photon_energy_correction
/// (Table 2 of "Photon energy corrections for RG-D", M. Tenorio Pita, 2026-12-08). In a pair with
/// one PCAL-only and one PCAL+ECAL photon, each photon is corrected with the curve of its own
/// category and the topology of the pair (Eq. 12 there).
///
/// Because the topology belongs to the pair, the correction is applied AFTER pairing: photons are
/// paired as reconstructed (find_gg_pairs, admissible_pair), then both photons of each pair are
/// corrected and the pair is recombined (corrected_pair below). Above the fitted range (about
/// 2.5 GeV) each curve is evaluated as it stands (extrapolated). Cuts::load() refuses coefficients
/// for which corr(E) <= 0 anywhere between photon.min_energy_gev and the beam energy, so the
/// division is always defined.

#include <cmath>
#include <cstddef>

#include "core/Types.hpp"

namespace pi0 {

/// One curve corr(E) = a + b/E + c/E^2.
struct PhotonEnergyCorrection {
    bool enabled{false};
    double a{}, b{}, c{};

    /// corr(E) = E_measured / E_true at measured energy e (GeV, > 0).
    [[nodiscard]] double corr(double e) const { return a + b / e + c / (e * e); }

    /// The factor that multiplies the photon's momentum vector: 1/corr(E) when enabled, 1 otherwise.
    /// A photon with |p| <= 0 is returned unscaled (there is no energy to evaluate corr at).
    [[nodiscard]] double scale(double e) const {
        if (!enabled || !(e > 0.0)) return 1.0;
        return 1.0 / corr(e);
    }
};

/// The four curves of one target and polarity: [category][topology].
struct CategorizedPhotonEnergyCorrection {
    bool enabled{false};
    PhotonEnergyCorrection pcal_only_same{}, pcal_only_different{};
    PhotonEnergyCorrection pcal_ecal_same{}, pcal_ecal_different{};

    /// The curve for a photon of this category in a pair of this topology.
    [[nodiscard]] const PhotonEnergyCorrection& curve(bool pcal_only, bool same_sector) const {
        if (pcal_only) return same_sector ? pcal_only_same : pcal_only_different;
        return same_sector ? pcal_ecal_same : pcal_ecal_different;
    }
};

/// The photon scaled by 1/corr(E) of its curve (direction, e_gamma_deg, sector and category kept).
[[nodiscard]] inline Photon corrected_photon(const Photon& g, const PhotonEnergyCorrection& curve) {
    const double k = curve.scale(g.p());
    Photon out = g;
    out.px = k * g.px;
    out.py = k * g.py;
    out.pz = k * g.pz;
    return out;
}

/// The pair (a, b) recombined after correcting both photons. Topology: same sector when
/// a.sector == b.sector. When `c` is disabled the photons are not scaled and this is the plain
/// combination of a and b (stageB_bin does not call it then, and keeps the uncorrected pair as is). i and j are set to the given indices (0 for a mixed pair, which has no
/// list to index). m_gg is clamped at 0 exactly as in core/Pairing.cpp (m^2 = E^2 - |p|^2 can
/// round below 0 for a collinear pair).
[[nodiscard]] inline GGPair corrected_pair(const Photon& a, const Photon& b,
                                           const CategorizedPhotonEnergyCorrection& c, std::size_t i = 0,
                                           std::size_t j = 0) {
    const bool same = (a.sector == b.sector);
    const Photon ca = c.enabled ? corrected_photon(a, c.curve(a.pcal_only, same)) : a;
    const Photon cb = c.enabled ? corrected_photon(b, c.curve(b.pcal_only, same)) : b;
    GGPair p{};
    p.i = i;
    p.j = j;
    p.px = ca.px + cb.px;
    p.py = ca.py + cb.py;
    p.pz = ca.pz + cb.pz;
    p.e = ca.e() + cb.e();
    const double p_mag = std::sqrt(p.px * p.px + p.py * p.py + p.pz * p.pz);
    const double m2 = p.e * p.e - p_mag * p_mag;
    p.mgg = (m2 > 0.0) ? std::sqrt(m2) : 0.0;
    return p;
}

}  // namespace pi0
