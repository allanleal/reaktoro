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

/// Convert a ThermoFun value into a real. ThermoFun gives the value and its exact derivatives ddt (per K) and ddp (per Pa);
/// the derivatives go into the gradient of the real, by the chain rule with the seeds of T and P.
auto convertScalar(const Reaktoro_::ThermoScalar& x, const real& T, const real& P) -> real
{
    real converted = static_cast<double>(x.val);  // val converts to double, but not to real by assignment
    converted[1] = static_cast<double>(x.ddt) * T[1] + static_cast<double>(x.ddp) * P[1];
    return converted;
}

auto convertProps(const ThermoFun::ThermoPropertiesSubstance& other, const ThermoFun::Substance& substance, const real& T, const real& P) -> StandardThermoProps
{
    StandardThermoProps converted;
    converted.G0  = convertScalar(other.gibbs_energy, T, P);
    converted.H0  = convertScalar(other.enthalpy, T, P);
    converted.V0  = convertScalar(other.volume, T, P);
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

        // Reaktoro adds RT ln(P/Pr) and RT ln(phi) of a gas in its activity models, so G of a gas must be that at the
        // reference pressure. ThermoFun adds both terms by default; this option removes them.
        engine.preferences().useStandardStateOfGases();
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
