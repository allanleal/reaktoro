// Reaktoro is a unified framework for modeling chemically reactive systems.
//
// Copyright © 2014-2024 Allan Leal
//
// This library is free software; you can redistribute it and/or
// modify it under the terms of the GNU Lesser General Public
// License as published by the Free Software Foundation; either
// version 2.1 of the License, or (at your option) any later version.
//
// This library is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
// Lesser General Public License for more details.
//
// You should have received a copy of the GNU Lesser General Public License
// along with this library. If not, see <http://www.gnu.org/licenses/>.

#include "ThermoFunEngine.hpp"

// Reaktoro includes
#include <Reaktoro/Common/Exception.hpp>

// ThermoFun includes
#include <ThermoFun/ThermoFun.h>

namespace Reaktoro {
namespace {

// The factor from a ThermoFun volume to m3/mol. ThermoFun 2.0 and newer give m3/mol (and define THERMOFUN_VOLUME_SI);
// older versions give J/bar.
#ifdef THERMOFUN_VOLUME_SI
constexpr double volumeToCubicMeters = 1.0;
#else
constexpr double volumeToCubicMeters = 1.0e-05;
#endif

// Reaktoro adds the terms RT ln(P/Pr) and RT ln(phi) of a gas in its activity models. So the standard properties of a gas
// must be those at the reference pressure. ThermoFun 2.0 adds both terms to G by default; these options remove them.
// Older versions of ThermoFun do not have the options (or have them off), and give G at the reference pressure.
template<typename Preferences>
auto removePressureTermOfGases(Preferences& p, int) -> decltype(p.apply_pressure_correction_to_gas_props = false, void())
{
    p.apply_pressure_correction_to_gas_props = false;
}
template<typename Preferences>
auto removePressureTermOfGases(Preferences&, long) -> void {}

template<typename Preferences>
auto removeFugacityTermOfGases(Preferences& p, int) -> decltype(p.cancel_fugacity_coefficient_in_gas_props = true, void())
{
    p.cancel_fugacity_coefficient_in_gas_props = true;
}
template<typename Preferences>
auto removeFugacityTermOfGases(Preferences&, long) -> void {}

template<typename Engine>
auto useStandardStateOfGases(Engine& engine, int) -> decltype(engine.preferences(), void())
{
    removePressureTermOfGases(engine.preferences(), 0);
    removeFugacityTermOfGases(engine.preferences(), 0);
}
template<typename Engine>
auto useStandardStateOfGases(Engine&, long) -> void {}

/// Convert a ThermoFun value into a real. ThermoFun 2.0 and newer give exact derivatives ddt (per K) and ddp (per Pa):
/// they go into the gradient of the real, by the chain rule with the seeds of T and P. Older versions: the value only.
template<typename Scalar>
auto convertScalar(const Scalar& x, const real& T, const real& P, double factor = 1.0) -> real
{
    // In ThermoFun 2.0 and newer, val is a number type that converts to double, but not to real by assignment
    real converted = static_cast<double>(x.val) * factor;
#ifdef THERMOFUN_VOLUME_SI
    converted[1] = (static_cast<double>(x.ddt) * T[1] + static_cast<double>(x.ddp) * P[1]) * factor;
#endif
    return converted;
}

auto convertProps(const ThermoFun::ThermoPropertiesSubstance& other, const ThermoFun::Substance& substance, const real& T, const real& P) -> StandardThermoProps
{
    StandardThermoProps converted;
    converted.G0  = convertScalar(other.gibbs_energy, T, P);
    converted.H0  = convertScalar(other.enthalpy, T, P);
    converted.V0  = convertScalar(other.volume, T, P, volumeToCubicMeters);
    converted.Cp0 = convertScalar(other.heat_capacity_cp, T, P);

    // Reaktoro expects zero standard molar volumes for gases.
    if(substance.aggregateState() == ThermoFun::AggregateState::GAS)
        converted.V0 = 0.0;

    return converted;
}

} // namespace

struct ThermoFunEngine::Impl
{
    /// The ThermoFun::ThermoEngine object.
    mutable ThermoFun::ThermoEngine engine; // mutable needed because some methods in ThermoFun is not const

    /// The ThermoFun::Database object.
    ThermoFun::Database database;

    /// Costruct a Impl object with given ThermoFun::Database object.
    Impl(const ThermoFun::Database& database)
    : engine(database), database(database)
    {
        // Set solvent symbol, the HGK, JN water solvent model are defined in this record
        engine.setSolventSymbol("H2O@");

        // The properties of gases at the reference pressure (see useStandardStateOfGases)
        useStandardStateOfGases(engine, 0);
    }

    /// Return the standard thermodynamic properties of a chemical species with given name.
    auto props(const real& T, const real& P, const String& species) const -> StandardThermoProps
    {
        auto const& substances = database.mapSubstances();
        const auto it = substances.find(species);

        errorif(it == substances.end(), "Expecting a species name that exists in the ThermoFun database, but got `", species, "` instead.");

        const auto substance = it->second;

        return props(T, P, substance);
    }

    /// Return the standard thermodynamic properties of a chemical species with given ThermoFun::Substance object.
    auto props(const real& T, const real& P, const ThermoFun::Substance& substance) const -> StandardThermoProps
    {
        double Tval = T.val();
        double Pval = P.val();
        const auto props = engine.thermoPropertiesSubstance(Tval, Pval, substance);
        return convertProps(props, substance, T, P);
    }
};

ThermoFunEngine::ThermoFunEngine(const ThermoFun::Database& database)
: pimpl(new Impl(database))
{}

auto ThermoFunEngine::database() const -> const ThermoFun::Database&
{
    return pimpl->database;
}

auto ThermoFunEngine::props(const real& T, const real& P, const String& species) const -> StandardThermoProps
{
    return pimpl->props(T, P, species);
}

auto ThermoFunEngine::props(const real& T, const real& P, const ThermoFun::Substance& substance) const -> StandardThermoProps
{
    return pimpl->props(T, P, substance);
}

} // namespace Reaktoro
