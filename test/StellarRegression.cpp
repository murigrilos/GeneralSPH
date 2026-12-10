#include "physics/Eos.h"
#include "physics/Constants.h"
#include "sph/initial/Stellar.h"
#include "sph/initial/Distribution.h"
#include "sph/Materials.h"
#include "system/Factory.h"
#include "thread/Scheduler.h"
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace Sph;
static void check(bool ok,const char* msg) { if(!ok) throw std::runtime_error(msg); }
static bool close(double a,double b,double tol=2e-5) { return std::abs(a-b)<=tol*std::max(std::abs(a),std::abs(b)); }
int main() { try {
    IdealGasEos ideal(5._f/3._f,0.62_f);
    const double R=double(Constants::gasConstant)/(0.62*Constants::molarMassConstant);
    check(close(ideal.getTemperature(1._f,Float(1.5*R*1e6)),1e6),"ideal temperature");
    GasRadiationEos eos(0.62_f);
    for(double rho:{1e-4,1.,1e3,1e5}) for(double T:{1e4,1e6,1e8}) {
        const double pg=rho*R*T, pr=double(Constants::radiationDensity)*std::pow(T,4)/3;
        const Float u=Float(1.5*R*T+3*pr/rho);
        auto pv=eos.evaluate(Float(rho),u);
        check(close(eos.getTemperature(Float(rho),u),T),"gas radiation T");
        check(close(pv[0],pg+pr),"gas radiation P");
        check(close(eos.getInternalEnergy(Float(rho),pv[0]),u),"energy round trip");
        check(close(eos.getDensity(pv[0],u),rho),"density round trip");
        const double eps=1e-3;
        const double dr=rho*eps;
        const double du=(pg+pr)/(rho*rho)*dr;
        const double dp=eos.evaluate(Float(rho+dr),Float(u+du))[0]-eos.evaluate(Float(rho-dr),Float(u-du))[0];
        check(close(double(pv[1])*pv[1],dp/(2*dr),3e-3),"adiabatic sound speed finite difference");
    }
    for (double n:{0.,1.,1.5,3.}) {
        auto f=Stellar::solveLaneEmden(Float(n));
        double root=n==0?std::sqrt(6.):n==1?3.141592653589793:n==1.5?3.653753736:6.89684862;
        check(close(f.getRange().upper(),root),"Lane Emden surface");
        check(f(Float(0))==1._f && f(f.getRange().upper())==0._f,"Lane Emden endpoints");
        if(n==0 || n==1) for(auto v:f) {double x=v.x; double y=n==0?1-x*x/6:(x==0?1:std::sin(x)/x); check(std::abs(v.y-y)<2e-5,"analytic profile");}
    }
    auto star=Stellar::polytropicStar(eos,Float(22.3*Constants::R_sun),Float(40.6*Constants::M_sun),1e-8_f,3._f);
    double radius=star.rho.getRange().upper(), m=0, last=0;
    for(auto v:star.rho) { double f=4*PI*double(v.x)*v.x*v.y; if(v.x>0) m+=(last+f)/2*radius/(star.rho.size()-1); last=f; }
    check(close(m,40.6*Constants::M_sun,2e-4),"integrated mass");
    BodySettings settings;
    settings.set(BodySettingsId::EOS,EosEnum::GAS_RADIATION)
        .set(BodySettingsId::RHEOLOGY_YIELDING,YieldingEnum::NONE)
        .set(BodySettingsId::DENSITY_RANGE,Interval(1e-8_f,INFTY))
        .set(BodySettingsId::MEAN_MOLECULAR_WEIGHT,0.62_f)
        .set(BodySettingsId::ADIABATIC_INDEX,5._f/3._f);
    SharedPtr<IMaterial> material=Factory::getMaterial(settings);
    auto scheduler=SequentialScheduler::getGlobalInstance();
    ParametrizedSpiralingDistribution distribution(123);
    auto particles=Stellar::generateIc(scheduler,material,distribution,10000,Float(radius),Float(40.6*Constants::M_sun),3._f);
    double pm=0;
    const auto& masses=particles.getValue<Float>(QuantityId::MASS);
    const auto& densities=particles.getValue<Float>(QuantityId::DENSITY);
    const auto& energies=particles.getValue<Float>(QuantityId::ENERGY);
    const auto& pressures=particles.getValue<Float>(QuantityId::PRESSURE);
    const auto& positions=particles.getValue<Vector>(QuantityId::POSITION);
    for(Size i=0;i<masses.size();++i) {
        pm+=masses[i];
        check(close(pressures[i],star.p(getLength(positions[i])),2e-5),"particle pressure profile");
        check(close(pressures[i],eos.evaluate(densities[i],energies[i])[0]),"particle EOS closure");
    }
    check(close(pm,40.6*Constants::M_sun,1e-6),"discrete particle mass");
    std::cout<<"Generated "<<masses.size()<<" particles; mass error="<<std::abs(pm/(40.6*Constants::M_sun)-1)<<"; continuous mass error="<<std::abs(m/(40.6*Constants::M_sun)-1)<<"\n";
    std::cout<<"PASS: EOS, inversions, sound speed, Lane-Emden roots/profiles, stellar mass\n";
    return 0;
} catch(const std::exception& e) { std::cerr<<e.what()<<"\n"; return 1; } }
