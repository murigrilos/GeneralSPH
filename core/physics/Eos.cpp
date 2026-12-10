#include "physics/Eos.h"
#include "math/Functional.h"
#include "physics/Constants.h"
#include "system/Settings.h"
#include <fstream>
#include <cmath>
#include <algorithm>
#include <stdexcept>

NAMESPACE_SPH_BEGIN

static Float bisectDensity(const IEos& eos, const Float p, const Float u, const Float rho0) {
    Float rhoMax = rho0;
    while (rhoMax < 1.e6_f * rho0) {
        rhoMax *= 2;
        if (eos.evaluate(rhoMax, u)[0] > p) {
            break;
        }
    }
    Float rhoMin = rho0;
    while (rhoMin > 1.e-6_f * rho0) {
        rhoMin *= 0.5;
        if (eos.evaluate(rhoMin, u)[0] < p) {
            break;
        }
    }

    auto func = [&eos, u, p0 = p](const Float rho) {
        Float p, cs;
        tie(p, cs) = eos.evaluate(rho, u);
        return p0 - p;
    };
    Optional<Float> root = getRoot(Interval(rhoMin, rhoMax), EPS, func);
    SPH_ASSERT(root);
    return root.value();
}

//-----------------------------------------------------------------------------------------------------------
// IdealGasEos implementation
//-----------------------------------------------------------------------------------------------------------

IdealGasEos::IdealGasEos(const Float gamma, const Float mu)
    : gamma(gamma), mu(mu) {
    if (!(gamma > 1._f && mu > 0._f)) {
        throw std::invalid_argument("Ideal gas requires gamma > 1 and molecular weight > 0");
    }
}

Pair<Float> IdealGasEos::evaluate(const Float rho, const Float u) const {
    const Float p = (gamma - 1._f) * u * rho;
    return { p, sqrt(gamma * p / rho) };
}

Float IdealGasEos::getTemperature(const Float UNUSED(rho), const Float u) const {
    return (gamma - 1._f) * u * mu * Constants::molarMassConstant / Constants::gasConstant;
}

Float IdealGasEos::getInternalEnergy(const Float rho, const Float p) const {
    return p / ((gamma - 1._f) * rho);
}

Float IdealGasEos::getDensity(const Float p, const Float u) const {
    return p / ((gamma - 1._f) * u);
}

Float IdealGasEos::getSpecificEntropy(const Float rho, const Float p) const {
    return p / pow(rho, gamma);
}

//-----------------------------------------------------------------------------------------------------------
// Gas + radiation EOS. Solve a monotonic linear + quartic equation in a
// dimensionless variable; no subtraction of nearly equal radiation energies.
// Double intermediates also avoid T^4 overflow in single precision builds.
static double gasRadRoot(const double linear, const double quartic, const double target) {
    if (target == 0.) return 0.;
    const double scale = std::min(target / linear, std::sqrt(std::sqrt(target / quartic)));
    const double A = linear * scale / target;
    const double B = 1. / target * quartic * scale * scale * scale * scale;
    double lo = 0., hi = 1., x = 1.;
    for (int i = 0; i < 64; ++i) {
        const double x2 = x*x;
        const double f = A*x + B*x2*x2 - 1.;
        if (std::abs(f) < 2.e-15) break;
        if (f > 0.) hi = x; else lo = x;
        const double next = x - f / (A + 4.*B*x2*x);
        x = next > lo && next < hi ? next : (lo+hi)/2.;
    }
    return scale*x;
}

GasRadiationEos::GasRadiationEos(const Float mu)
    : R(double(Constants::gasConstant) / (double(mu)*Constants::molarMassConstant)) {
    if (!(mu > 0._f)) throw std::invalid_argument("Molecular weight must be positive");
}

Float GasRadiationEos::getTemperature(const Float rho, const Float u) const {
    if (!(rho > 0._f && u >= 0._f)) throw std::domain_error("Gas+radiation EOS requires positive density and nonnegative energy");
    return Float(gasRadRoot(1.5*R, double(Constants::radiationDensity)/rho, u));
}

Pair<Float> GasRadiationEos::evaluate(const Float rho, const Float u) const {
    const double T = getTemperature(rho, u);
    if (T == 0.) return {0._f, 0._f};
    const double pg = rho*R*T;
    const double pr = double(Constants::radiationDensity)*T*T*T*T/3.;
    const double p = pg+pr;
    // (dP/drho)_s = (dP/drho)_T + T/(rho^2 cv)*(dP/dT)_rho^2.
    const double c2 = (pg + (pg+4.*pr)*(pg+4.*pr)/(1.5*pg+12.*pr))/rho;
    return {Float(p), Float(std::sqrt(c2))};
}

Float GasRadiationEos::getInternalEnergy(const Float rho, const Float p) const {
    if (!(rho > 0._f && p >= 0._f)) throw std::domain_error("Gas+radiation EOS requires positive density and nonnegative pressure");
    const double a = Constants::radiationDensity;
    const double T = gasRadRoot(rho*R, a/3., p);
    return Float(1.5*R*T + a*T*T*T*T/rho);
}

Float GasRadiationEos::getDensity(const Float p, const Float u) const {
    if (!(p > 0._f && u > 0._f)) throw std::domain_error("Gas+radiation density inversion requires positive p and u");
    // p/(rho*u) lies between 1/3 (radiation) and 2/3 (gas).
    double lo = 1.5*double(p)/u, hi = 3.*double(p)/u;
    for (int i=0; i<64; ++i) {
        const double rho = (lo+hi)/2.;
        const double T = gasRadRoot(1.5*R, double(Constants::radiationDensity)/rho, u);
        // Equivalent to pg+pr using total energy, monotone in density.
        if (rho*(double(u)/3. + R*T/2.) < p) lo = rho; else hi = rho;
    }
    return Float((lo+hi)/2.);
}

//-----------------------------------------------------------------------------------------------------------
// Polytropic implementation
//-----------------------------------------------------------------------------------------------------------

PolytropicEos::PolytropicEos(const Float K, const Float gamma)
    : K(K)
    , gamma(gamma) {}

Pair<Float> PolytropicEos::evaluate(const Float rho, const Float UNUSED(u)) const {
    const Float p = K * pow(rho, gamma);
    return { p, sqrt(gamma * p / rho) };
}

Float PolytropicEos::getTemperature(const Float UNUSED(rho), const Float UNUSED(u)) const {
    NOT_IMPLEMENTED;
}

Float PolytropicEos::getInternalEnergy(const Float UNUSED(rho), const Float UNUSED(p)) const {
    NOT_IMPLEMENTED;
}

Float PolytropicEos::getDensity(const Float p, const Float UNUSED(u)) const {
    return pow(p / K, 1.f / gamma);
}

//-----------------------------------------------------------------------------------------------------------
// PengRobinsonEosimplementation
//-----------------------------------------------------------------------------------------------------------

PengRobinsonEos::PengRobinsonEos(const Float mu, const Float omega, const Float P_crit, const Float T_crit)
    : M(mu * Constants::molarMassConstant)
    , omega(omega)
    , P_crit(P_crit)
    , T_crit(T_crit) {
    a = 0.45724_f * sqr(Constants::gasConstant) * sqr(T_crit) / sqr(P_crit);
    b = 0.07780_f * Constants::gasConstant * T_crit / P_crit;
    c_p = Constants::gasConstant / M;

    Array<Float> temperatures;
    Float T = 0._f;
    Float u = 0._f;
    Float drho = 10;
    while (evaluatePressure(drho, T) < 0) {
        T += 1._f;
    }
    for (Float rho = drho; rho < 1.e5_f; rho += drho) {
        const Float P = evaluatePressure(rho, T);
        const Float du = P / sqr(rho) * drho;
        const Float V_m = M / rho;
        const Float dp_dT = Constants::gasConstant / (V_m - b);
        T += 1.f / c_p * (du + (T * dp_dT - P) * drho / sqr(rho));
        u += du;
        SPH_ASSERT(T > 0 && u > 0, T, u);     
    }
}

Pair<Float> PengRobinsonEos::evaluate(const Float rho, const Float u) const {
    const Float T = max(u / c_p, 0._f);
    const Float p = evaluatePressure(rho, T);
    return { p, sqrt(1.666_f * p / rho) };
}

Float PengRobinsonEos::evaluatePressure(const Float rho, const Float T) const {
    const Float V_m = M / rho;
    const Float T_r = T / T_crit;
    const Float kappa = 0.37464_f + 1.54226_f * omega - 0.26992_f * sqr(omega);
    const Float alpha = sqr(1 + kappa * (1 - sqrt(T_r)));
    const Float p = Constants::gasConstant * T / (V_m - b) - a * alpha / (sqr(V_m) + 2 * b * V_m - sqr(b));
    SPH_ASSERT(isReal(p) && (T == 0 || p >= 0), p);
    return p;
}

//-----------------------------------------------------------------------------------------------------------
// TaitEos implementation
//-----------------------------------------------------------------------------------------------------------

TaitEos::TaitEos(const BodySettings& settings) {
    c0 = settings.get<Float>(BodySettingsId::TAIT_SOUND_SPEED);
    rho0 = settings.get<Float>(BodySettingsId::DENSITY);
    gamma = settings.get<Float>(BodySettingsId::TAIT_GAMMA);
    c_p = settings.get<Float>(BodySettingsId::HEAT_CAPACITY);
}

Pair<Float> TaitEos::evaluate(const Float rho, const Float UNUSED(u)) const {
    const Float p = sqr(c0) * rho0 / gamma * (pow(rho / rho0, gamma) - 1._f);
    return { p, c0 };
}

Float TaitEos::getTemperature(const Float UNUSED(rho), const Float u) const {
    return u / c_p;
}

//-----------------------------------------------------------------------------------------------------------
// MieGruneisenEos implementation
//-----------------------------------------------------------------------------------------------------------

MieGruneisenEos::MieGruneisenEos(const BodySettings& settings) {
    c0 = settings.get<Float>(BodySettingsId::BULK_SOUND_SPEED);
    rho0 = settings.get<Float>(BodySettingsId::DENSITY);
    Gamma = settings.get<Float>(BodySettingsId::GRUNEISEN_GAMMA);
    s = settings.get<Float>(BodySettingsId::HUGONIOT_SLOPE);
    c_p = settings.get<Float>(BodySettingsId::HEAT_CAPACITY);
}

Pair<Float> MieGruneisenEos::evaluate(const Float rho, const Float u) const {
    const Float chi = 1._f - rho0 / rho;
    SPH_ASSERT(isReal(chi));
    const Float num = rho0 * sqr(c0) * chi * (1._f - 0.5_f * Gamma * chi);
    const Float denom = sqr(1._f - s * chi);
    SPH_ASSERT(denom != 0._f);
    return { num / denom + Gamma * u * rho, c0 }; /// \todo derive the sound speed
}

Float MieGruneisenEos::getTemperature(const Float UNUSED(rho), const Float u) const {
    return u / c_p;
}

//-----------------------------------------------------------------------------------------------------------
// TillotsonEos implementation
//-----------------------------------------------------------------------------------------------------------

TillotsonEos::TillotsonEos(const BodySettings& settings) {
    u0 = settings.get<Float>(BodySettingsId::TILLOTSON_SUBLIMATION);
    uiv = settings.get<Float>(BodySettingsId::TILLOTSON_ENERGY_IV);
    ucv = settings.get<Float>(BodySettingsId::TILLOTSON_ENERGY_CV);
    a = settings.get<Float>(BodySettingsId::TILLOTSON_SMALL_A);
    b = settings.get<Float>(BodySettingsId::TILLOTSON_SMALL_B);
    rho0 = settings.get<Float>(BodySettingsId::DENSITY);
    A = settings.get<Float>(BodySettingsId::BULK_MODULUS);
    B = settings.get<Float>(BodySettingsId::TILLOTSON_NONLINEAR_B);
    alpha = settings.get<Float>(BodySettingsId::TILLOTSON_ALPHA);
    beta = settings.get<Float>(BodySettingsId::TILLOTSON_BETA);
    c_p = settings.get<Float>(BodySettingsId::HEAT_CAPACITY);
}

Pair<Float> TillotsonEos::evaluate(const Float rho, const Float u) const {
    const Float eta = rho / rho0;
    const Float mu = eta - 1._f;
    const Float denom = u / (u0 * eta * eta) + 1._f;
    SPH_ASSERT(isReal(denom));
    SPH_ASSERT(isReal(eta));
    // compressed phase
    const Float pc = (a + b / denom) * rho * u + A * mu + B * mu * mu;
    Float dpdu = a * rho + b * rho / sqr(denom);
    Float dpdrho = a * u + b * u * (3._f * denom - 2._f) / sqr(denom) + A / rho0 + 2._f * B * mu / rho0;
    const Float csc = dpdrho + dpdu * pc / (rho * rho);
    SPH_ASSERT(isReal(csc));

    // expanded phase
    const Float rhoExp = rho0 / rho - 1._f;
    const Float betaExp = exp(-min(beta * rhoExp, 70._f));
    const Float alphaExp = exp(-min(alpha * sqr(rhoExp), 70._f));
    const Float pe = a * rho * u + (b * rho * u / denom + A * mu * betaExp) * alphaExp;
    dpdu = a * rho + alphaExp * b * rho / sqr(denom);
    dpdrho = a * u + alphaExp * (b * u * (3._f * denom - 2._f) / sqr(denom)) +
             alphaExp * (b * u * rho / denom) * rho0 * (2._f * alpha * rhoExp) / sqr(rho) +
             alphaExp * A * betaExp * (1._f / rho0 + rho0 * mu / sqr(rho) * (2._f * alpha * rhoExp + beta));
    Float cse = dpdrho + dpdu * pe / (rho * rho);
    SPH_ASSERT(isReal(cse));
    cse = max(cse, 0._f);

    // select phase based on internal energy
    Float p = pc, cs = csc;
    if (rho <= rho0 && u > ucv) {
        p = pe;
        cs = cse;
    } else if (rho <= rho0 && u > uiv && u <= ucv) {
        p = ((u - uiv) * pe + (ucv - u) * pc) / (ucv - uiv);
        cs = ((u - uiv) * cse + (ucv - u) * csc) / (ucv - uiv);
    }
    // clamp sound speed to prevent negative values
    cs = max(cs, 0.25_f * A / rho0);

    SPH_ASSERT(isReal(p) && isReal(cs) && cs > 0._f);
    return { p, sqrt(cs) };
}

Float TillotsonEos::getInternalEnergy(const Float rho, const Float p) const {
    // try compressed phase first
    const Float eta = rho / rho0;
    const Float mu = eta - 1._f;
    const Float x = (p - A * mu - B * sqr(mu)) / rho;
    const Float l = a;
    const Float m = u0 * sqr(eta) * (a + b) - x;
    const Float n = -x * u0 * sqr(eta);
    const Float u = (-m + sqrt(sqr(m) - 4._f * l * n)) / (2._f * l);
    SPH_ASSERT(isReal(u));

    if (rho <= rho0 && u > uiv) {
        // this is actually in expanded regime, find root
        auto func = [this, rho, p0 = p](const Float u) {
            Float p, cs;
            tie(p, cs) = this->evaluate(rho, u);
            return p0 - p;
        };
        /// \todo optimize, find proper upper bound
        Optional<Float> root = getRoot(Interval(0._f, u0), EPS, func);
        SPH_ASSERT(root);
        // if no root exists, return the compressed u to avoid crashing
        return root.valueOr(u);
    } else {
        return u;
    }
}

Float TillotsonEos::getDensity(const Float p, const Float u) const {
    // both phases are highly non-linear in density, no chance of getting an analytic solution ...
    // so let's find the root
    return bisectDensity(*this, p, u, rho0);
}

Float TillotsonEos::getTemperature(const Float UNUSED(rho), const Float u) const {
    return u / c_p;
}

//-----------------------------------------------------------------------------------------------------------
// SimplifiedTillotsonEos implementation
//-----------------------------------------------------------------------------------------------------------

SimplifiedTillotsonEos::SimplifiedTillotsonEos(const BodySettings& settings) {
    const Float a = settings.get<Float>(BodySettingsId::TILLOTSON_SMALL_A);
    const Float b = settings.get<Float>(BodySettingsId::TILLOTSON_SMALL_B);
    c = a + b;
    rho0 = settings.get<Float>(BodySettingsId::DENSITY);
    A = settings.get<Float>(BodySettingsId::BULK_MODULUS);
    c_p = settings.get<Float>(BodySettingsId::HEAT_CAPACITY);
}

Pair<Float> SimplifiedTillotsonEos::evaluate(const Float rho, const Float u) const {
    const Float mu = rho / rho0 - 1._f;
    const Float p = c * rho * u + A * mu;
    const Float cs = sqrt(A / rho0); /// \todo Correctly, has to depend on u!
    return { p, cs };
}

Float SimplifiedTillotsonEos::getTemperature(const Float UNUSED(rho), const Float u) const {
    return u / c_p;
}

//-----------------------------------------------------------------------------------------------------------
// HubbardMacFarlaneEos implementation
//-----------------------------------------------------------------------------------------------------------

static RegisterEnum<HubbardMacFarlaneEos::Type> sType({
    { HubbardMacFarlaneEos::Type::ROCK, "rock", "Suitable for rocky cores of planets." },
    { HubbardMacFarlaneEos::Type::ICE, "ice", "Suitable for icy mantles of planets." },
    { HubbardMacFarlaneEos::Type::GAS, "gas", "Suitable for H/He atmospheres." },
});

// http://etheses.dur.ac.uk/13349/1/thesis_jacob_kegerreis.pdf?DDD25+
HubbardMacFarlaneEos::HubbardMacFarlaneEos(const Type type, ArrayView<const Abundance> abundances)
    : type(type) {
    c_v = 0;
    const Float n = type == Type::ICE ? 2.1_f : 3._f;
    for (const Abundance& a : abundances) {
        c_v += a.fraction * a.numberOfAtoms * n * Constants::gasConstant / a.molarMass;
    }
    c_v *= 1000; // cgs -> si

    switch (type) {
    case Type::ICE:
        rho0 = 947.8_f;
        A = 2e9_f;
        break;
    case Type::ROCK:
        rho0 = 2704.8_f;
        A = 2e10_f;
        break;
    case Type::GAS:
        rho0 = 5._f;
        break;
    default:
        NOT_IMPLEMENTED;
    }
}

Pair<Float> HubbardMacFarlaneEos::evaluate(const Float rho, const Float u) const {
    const Float rho_cgs = rho * 1.e-3_f;
    Float p;
    const Float clampedRho = min(rho_cgs, 6._f);
    switch (type) {
    case Type::ICE: {
        const Float p0_Mbar =
            pow(rho_cgs, 4.067_f) * exp(-3.097_f - 0.228_f * clampedRho - 0.0102_f * sqr(clampedRho));
        SPH_ASSERT(p0_Mbar > 0);
        p = p0_Mbar * 1.e11_f + 4 * rho * u;
        break;
    }
    case Type::ROCK: {
        const Float p0_Mbar =
            pow(rho_cgs, 14.563_f) * exp(-15.041_f - 2.130_f * clampedRho + 0.0483_f * sqr(clampedRho));
        SPH_ASSERT(p0_Mbar > 0);
        p = p0_Mbar * 1.e11_f + 4 * rho * u;
        break;
    }
    case Type::GAS: {
        const Float T = max(u / c_v, 1._f);
        const Float u1 = -16.05895_f;
        const Float u2 = 1.22808_f;
        const Float u3 = -0.0217930_f;
        const Float u4 = 0.141021_f;
        const Float u5 = 0.147156_f;
        const Float u6 = 0.277708_f;
        const Float u7 = 0.0455347_f;
        const Float u8 = -0.0558596_f;
        const Float x = log(rho / rho0);
        const Float y = log(T);
        const Float logP =
            u1 + u2 * y + u3 * sqr(y) + u4 * x * y + u5 * x + u6 * sqr(x) + u7 * pow<3>(x) + u8 * y * sqr(x);
        p = exp(logP) * 1e11_f;
        SPH_ASSERT(p > 0);
    } break;
    default:
        NOT_IMPLEMENTED;
    }

    Float cs;
    if (type == Type::GAS) {
        const Float gamma = 1.6667f;
        cs = sqrt(gamma * p / rho);
    } else {
        cs = sqrt(A / rho);
    }
    return { p, cs };
}

Float HubbardMacFarlaneEos::getInternalEnergy(const Float rho, const Float p) const {
    NOT_IMPLEMENTED;
}

Float HubbardMacFarlaneEos::getDensity(const Float p, const Float u) const {
    // both phases are highly non-linear in density, no chance of getting an analytic solution ...
    // so let's find the root
    return bisectDensity(*this, p, u, rho0);
}

//-----------------------------------------------------------------------------------------------------------
// MurnaghanEos implementation
//-----------------------------------------------------------------------------------------------------------

MurnaghanEos::MurnaghanEos(const BodySettings& settings) {
    rho0 = settings.get<Float>(BodySettingsId::DENSITY);
    A = settings.get<Float>(BodySettingsId::BULK_MODULUS);
    c_p = settings.get<Float>(BodySettingsId::HEAT_CAPACITY);
}

Pair<Float> MurnaghanEos::evaluate(const Float rho, const Float UNUSED(u)) const {
    const Float cs = sqrt(A / rho0);
    const Float p = sqr(cs) * (rho - rho0);
    return { p, cs };
}

Float MurnaghanEos::getTemperature(const Float UNUSED(rho), const Float u) const {
    return u / c_p;
}

Lut<Float> computeAdiabat(const IEos& eos, const Interval& range, float u0, Size resolution) {
    // For adiabat, ds=0, this du/d(rho) = P/rho^2
    Float u = u0;
    Float drho = range.size() / resolution;
    Array<Float> us;
    for (Float rho = range.lower(); rho < range.upper(); rho += drho) {
        const Float P = eos.evaluate(rho, u)[0];
        const Float dudrho = max(P, 0._f) / sqr(rho);
        u += dudrho * drho;
        SPH_ASSERT(u >= 0.f);
        us.push(u);
    }
    return Lut<Float>(range, std::move(us));
}

NAMESPACE_SPH_END
