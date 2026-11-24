#pragma once

/// \file PhotonEnergyCorrection.hpp
/// \brief Data-driven photon energy correction from the pi0 mass (CLAS note 2006-015), v1.1.0.
///
/// corr(E) = a + b/E + c/E^2 = E_measured / E_true, E = the photon's MEASURED (uncorrected) energy
/// in GeV. Measured on the data as corr(E) = (M'/m_pi0)^2, with the reference photon (0.5 to 0.9 GeV)
/// already corrected and the binned photon left as reconstructed, so corr(E) is the binned photon's
/// E_measured/E_true. The correction is E_corrected = E_measured / corr(E_measured): the momentum vector
/// is scaled by 1/corr(E), so the direction (and g_e_gamma_deg) does not change.
///
/// One (a, b, c) per target and per torus polarity, from cuts.json
/// /polarities/<polarity>/photon_energy_correction. Above the fitted range (about 2.5 GeV) the function
/// is evaluated as it stands (extrapolated), as the note does (Sec. 4.2). Below 0.2 GeV there are no
/// photons (photon.min_energy_gev). Cuts::load() refuses coefficients for which corr(E) <= 0 anywhere
/// between photon.min_energy_gev and the beam energy, so the division below is always defined.

namespace pi0 {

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

}  // namespace pi0
