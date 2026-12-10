#include "sph/initial/Stellar.h"
#include "objects/geometry/Domain.h"
#include "objects/utility/IteratorAdapters.h"
#include "physics/Constants.h"
#include "physics/Eos.h"
#include "quantities/Quantity.h"
#include "sph/Materials.h"
#include "sph/initial/Distribution.h"
#include "system/Factory.h"
#include "thread/Scheduler.h"
#include <cmath>
#include <algorithm>

NAMESPACE_SPH_BEGIN

// Integrate theta and q=-xi^2 theta' together. Regular central series,
// RK4, and a zero-crossing interpolation avoid a biased surface radius.
namespace {
struct LaneResult { Lut<Float> theta; double surfaceSlope; bool finiteSurface; };
LaneResult integrateLane(const Float n, const Float dz, const Float zmax) {
    if (!(n >= 0 && n <= 5 && dz > 0 && zmax > dz))
        throw InvalidSetup("Invalid Lane-Emden parameters");
    const double step=dz, index=n;
    double x=step, y=1-x*x/6+index*x*x*x*x/120;
    double q=x*x*x/3-index*x*x*x*x*x/30;
    Array<Float> values; values.push(1._f); values.push(Float(y));
    auto f=[&](double r,double t) { return r*r*std::pow(std::max(0.,t),index); };
    bool surface=false;
    double end=x, slope=-q/(x*x);
    while (x+step <= double(zmax)+step*1.e-6) {
        const double h=step, half=x+h/2, next=x+h;
        const double k1=-q/(x*x), l1=f(x,y);
        const double k2=-(q+h*l1/2)/(half*half), l2=f(half,y+h*k1/2);
        const double k3=-(q+h*l2/2)/(half*half), l3=f(half,y+h*k2/2);
        const double k4=-(q+h*l3)/(next*next), l4=f(next,y+h*k3);
        const double yn=y+h*(k1+2*k2+2*k3+k4)/6;
        const double qn=q+h*(l1+2*l2+2*l3+l4)/6;
        if (yn <= 0) {
            const double t=y/(y-yn);
            end=x+t*h;
            slope=-(q+t*(qn-q))/(end*end);
            surface=true;
            break;
        }
        x=next; y=yn; q=qn; end=x; slope=-q/(x*x);
        values.push(Float(y));
    }
    if (!surface) return {Lut<Float>(Interval(0._f,Float(end)),std::move(values)),slope,false};
    // Regrid onto equally spaced points ending exactly at the surface.
    const Size count=values.size()+1;
    Array<Float> out(count);
    for (Size i=0;i<count-1;++i) {
        const double pos=end*double(i)/double(count-1)/step;
        const Size j=Size(pos);
        const double right=j+1<values.size()?double(values[j+1]):0.;
        const double width=j+1<values.size()?1.:(end/step-j);
        out[i]=Float(values[j]+(right-values[j])*(pos-j)/width);
    }
    out[count-1]=0._f;
    return {Lut<Float>(Interval(0._f,Float(end)),std::move(out)),slope,true};
}
}

Lut<Float> Stellar::solveLaneEmden(const Float n, const Float dz, const Float z_max) {
    return integrateLane(n,dz,z_max).theta;
}

Stellar::Star Stellar::polytropicStar(const IEos& eos,
    const Float radius,
    const Float mass,
    const Float rho_min,
    const Float n) {
    const Float G = Constants::gravity;

    if (!(radius > 0 && mass > 0 && rho_min >= 0 && n >= 0 && n < 5))
        throw InvalidSetup("Finite polytrope requires positive mass/radius and 0 <= n < 5");
    auto solution = integrateLane(n, 1.e-3_f, 1.e3_f);
    if (!solution.finiteSurface) throw InvalidSetup("Polytrope surface outside integration domain");
    const Lut<Float>& phi = solution.theta;
    const double z_star = phi.getRange().upper();
    const double dphi_star = solution.surfaceSlope;

    const Float rho_avg = mass / sphereVolume(radius);
    const Float rho_c = rho_avg * z_star / (-3._f * dphi_star);
    const Float P_c = Float(double(G) * sqr(double(mass)/double(radius)/double(radius)) / (4. * PI * (n + 1) * sqr(dphi_star)));

    Array<Float> rho(phi.size()), u(phi.size()), P(phi.size());
    for (auto el : iterateWithIndex(phi)) {
        const Size i = el.index();
        const Float x = el.value().y;
        rho[i] = max(rho_c * (n == 0 ? 1._f : pow(x, n)), max(rho_min, rho_c*1.e-15_f));
        P[i] = P_c * pow(x, n + 1);
        u[i] = eos.getInternalEnergy(rho[i], P[i]);

        SPH_ASSERT(rho[i] > 0 && P[i] >= 0, rho[i], P[i]);
    }

    Star star;
    const Interval range(0._f, radius);
    star.p = Lut<Float>(range, std::move(P));
    star.rho = Lut<Float>(range, std::move(rho));
    star.u = Lut<Float>(range, std::move(u));

    return star;
}

Storage Stellar::generateIc(const SharedPtr<IScheduler>& scheduler,
    const SharedPtr<IMaterial>& material,
    const IDistribution& distribution,
    const Size N,
    const Float radius,
    const Float mass, const Float structuralIndex) {
    SphericalDomain domain(Vector(0._f), radius);
    Array<Vector> points = distribution.generate(*scheduler, N, domain);

    const RawPtr<EosMaterial> eos = dynamicCast<EosMaterial>(material.get());
    if (!eos) {
        throw Exception("Cannot generate IC without equation of state");
    }
    const Float rho_min = material->getParam<Interval>(BodySettingsId::DENSITY_RANGE).lower();
    const Float gamma = material->getParam<Float>(BodySettingsId::ADIABATIC_INDEX);
    const Float n = structuralIndex >= 0 ? structuralIndex : 1._f / (gamma - 1._f);
    Star star = polytropicStar(eos->getEos(), radius, mass, rho_min, n);

    Array<Float> m(points.size());
    Array<Float> rho(points.size());
    Array<Float> u(points.size());
    Array<Float> p(points.size());
    if (points.empty()) throw InvalidSetup("Stellar distribution generated no particles");
    const Float v = domain.getVolume() / points.size();
    double sampledMass = 0.;
    for (Size i = 0; i < points.size(); ++i) {
        const Float r = getLength(points[i]);
        rho[i] = star.rho(r);
        p[i] = star.p(r);
        u[i] = eos->getEos().getInternalEnergy(rho[i], p[i]);
        m[i] = rho[i] * v;
        sampledMass += m[i];
    }

    if (!(sampledMass > 0)) throw InvalidSetup("Invalid sampled stellar mass");
    for (Float& mi : m) mi = Float(double(mi)*double(mass)/sampledMass);

    /// \todo add to params
    const Float eta = material->getParam<Float>(BodySettingsId::SMOOTHING_LENGTH_ETA);
    for (Size i = 0; i < points.size(); ++i) {
        points[i][H] *= eta;
    }

    Storage storage(material);

    storage.insert<Vector>(QuantityId::POSITION, OrderEnum::SECOND, std::move(points));
    storage.insert<Float>(QuantityId::MASS, OrderEnum::ZERO, std::move(m));
    storage.insert<Float>(QuantityId::ENERGY, OrderEnum::ZERO, std::move(u));
    storage.insert<Float>(QuantityId::DENSITY, OrderEnum::ZERO, std::move(rho));
    storage.insert<Float>(QuantityId::PRESSURE, OrderEnum::ZERO, std::move(p));
    storage.insert<Float>(QuantityId::SOUND_SPEED, OrderEnum::ZERO, 100._f);
    storage.insert<Size>(QuantityId::FLAG, OrderEnum::ZERO, 0);

    MaterialInitialContext context;
    context.scheduler = scheduler;
    context.rng = makeRng<UniformRng>();
    material->create(storage, context);

    return storage;
}

NAMESPACE_SPH_END
