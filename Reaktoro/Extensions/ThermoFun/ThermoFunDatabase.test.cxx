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

// Catch includes
#include <catch2/catch.hpp>

// ThermoFun includes
#include <ThermoFun/Database.h>
#include <ThermoFun/ThermoEngine.h>

// Reference values that changed in ThermoFun 2.0 (THERMOFUN_VOLUME_SI is defined from 2.0):
// - Cp0 of CO2(g) has the residual heat capacity of its fluid equation of state (CORK, implementation consistent);
// - V0 of Calcite has the Landau volume term also at exactly 298.15 K and 1 bar (ThermoFun 0.x left it out at that point).
#ifdef THERMOFUN_VOLUME_SI
const auto expectedCp0CO2 = 3.730939e+01;
const auto expectedV0Calcite = 3.697821e-05;
#else
const auto expectedCp0CO2 = 3.710812e+01;
const auto expectedV0Calcite = 3.689000e-05;
#endif

// Reaktoro includes
#include <Reaktoro/Extensions/ThermoFun/ThermoFunDatabase.hpp>
using namespace Reaktoro;

TEST_CASE("Testing ThermoFunDatabase", "[ThermoFunDatabase]")
{
    ThermoFunDatabase::disableLogging(); // Disable logs from ThermoFun for the tests below that are expected to overwrite species or raise exceptions

    const auto T = 298.15;
    const auto P = 1.0e5;

    auto const aq17path = REAKTORO_DATABASES_DIR"/thermofun/aq17-thermofun.json";
    auto const cemdata18path = REAKTORO_DATABASES_DIR"/thermofun/cemdata18-thermofun.json";

    Species species;
    StandardThermoProps props;

    //--------------------------------------------------------------------------------------------------
    // Testing constructor ThermoFunDatabase(name)
    //--------------------------------------------------------------------------------------------------
    CHECK_NOTHROW( ThermoFunDatabase("aq17") );
    CHECK_NOTHROW( ThermoFunDatabase("cemdata18") );
    CHECK_NOTHROW( ThermoFunDatabase("heracles") );
    CHECK_NOTHROW( ThermoFunDatabase("mines16") );
    CHECK_NOTHROW( ThermoFunDatabase("psinagra-12-07") );
    CHECK_NOTHROW( ThermoFunDatabase("slop98-organic") );
    CHECK_NOTHROW( ThermoFunDatabase("slop98") );

    //--------------------------------------------------------------------------------------------------
    // Testing construction of ThermoFunDatabase with other methods
    //--------------------------------------------------------------------------------------------------
    WHEN("Constructing ThermoFunDatabase using ThermoFunDatabase(filename)::fromFiles")
    {
        auto const db1 = ThermoFunDatabase("aq17");
        auto const db2 = ThermoFunDatabase(ThermoFun::Database(aq17path));
        auto const db3 = ThermoFunDatabase::fromFile(aq17path);
        auto const db4 = ThermoFunDatabase::fromFiles({ aq17path });

        Vec<ThermoFunDatabase> dbs = {db1, db2, db3, db4};

        for(auto const& db : dbs)
        {
            //--------------------------------------------------------------------------------------------------
            // Testing attributes and thermodynamic properties of H2O@
            //--------------------------------------------------------------------------------------------------
            species = db.species().get("H2O@");
            CHECK( species.formula().equivalent("H2O") );
            CHECK( species.substance() == "Water HGK" );
            CHECK( species.aggregateState() == AggregateState::Aqueous );
            CHECK( species.charge() == 0 );
            CHECK( species.molarMass() == Approx(0.0180153) );

            props = species.standardThermoProps(T, P);
            CHECK( props.G0  == Approx(-2.371817e+05) );
            CHECK( props.H0  == Approx(-2.858310e+05) );
            CHECK( props.V0  == Approx( 1.806862e-05) );
            CHECK( props.VT0 == Approx(0.00000000000) );
            CHECK( props.VP0 == Approx(0.00000000000) );
            CHECK( props.Cp0 == Approx( 7.532758e+01) );

            //--------------------------------------------------------------------------------------------------
            // Testing attributes and thermodynamic properties of CO3-2
            //--------------------------------------------------------------------------------------------------
            species = db.species().get("CO3-2");
            CHECK( species.formula().equivalent("CO3-2") );
            CHECK( species.substance() == "CO3-2 carbonate ion" );
            CHECK( species.aggregateState() == AggregateState::Aqueous );
            CHECK( species.charge() == -2 );
            CHECK( species.molarMass() == Approx(0.0600100979) );

            props = species.standardThermoProps(T, P);
            CHECK( props.G0  == Approx(-5.279830e+05) );
            CHECK( props.H0  == Approx(-6.752359e+05) );
            CHECK( props.V0  == Approx(-6.063738e-06) );
            CHECK( props.VT0 == Approx(0.00000000000) );
            CHECK( props.VP0 == Approx(0.00000000000) );
            CHECK( props.Cp0 == Approx(-3.228612e+02) );

            //--------------------------------------------------------------------------------------------------
            // Testing attributes and thermodynamic properties of Ca+2
            //--------------------------------------------------------------------------------------------------
            species = db.species().get("Ca+2");
            CHECK( species.formula().equivalent("Ca+2") );
            CHECK( species.substance() == "Ca+2 ion" );
            CHECK( species.aggregateState() == AggregateState::Aqueous );
            CHECK( species.charge() == +2 );
            CHECK( species.molarMass() == Approx(0.040076902) );

            props = species.standardThermoProps(T, P);
            CHECK( props.G0  == Approx(-5.528210e+05) );
            CHECK( props.H0  == Approx(-5.431003e+05) );
            CHECK( props.V0  == Approx(-1.844093e-05) );
            CHECK( props.VT0 == Approx(0.00000000000) );
            CHECK( props.VP0 == Approx(0.00000000000) );
            CHECK( props.Cp0 == Approx(-3.099935e+01) );

            //--------------------------------------------------------------------------------------------------
            // Testing attributes and thermodynamic properties of CO2
            //--------------------------------------------------------------------------------------------------
            species = db.species().get("CO2");
            CHECK( species.formula().equivalent("CO2") );
            CHECK( species.substance() == "Carbon dioxide (CO2)" );
            CHECK( species.aggregateState() == AggregateState::Gas );
            CHECK( species.charge() == 0 );
            CHECK( species.molarMass() == Approx(0.0440096006) );

            props = species.standardThermoProps(T, P);
            CHECK( props.G0  == Approx(-3.943510e+05) );
            CHECK( props.H0  == Approx(-3.935472e+05) );
            CHECK( props.V0  == Approx(0.00000000000) );
            CHECK( props.VT0 == Approx(0.00000000000) );
            CHECK( props.VP0 == Approx(0.00000000000) );
            CHECK( props.Cp0 == Approx(expectedCp0CO2) );

            //--------------------------------------------------------------------------------------------------
            // Testing attributes and thermodynamic properties of Calcite
            //--------------------------------------------------------------------------------------------------
            species = db.species().get("Calcite");
            CHECK( species.formula().equivalent("CaCO3") );
            CHECK( species.substance() == "Calcite (cc)" );
            CHECK( species.aggregateState() == AggregateState::CrystallineSolid );
            CHECK( species.charge() == 0 );
            CHECK( species.molarMass() == Approx(0.1000869999) );

            props = species.standardThermoProps(T, P);
            CHECK( props.G0  == Approx(-1.129195e+06) );
            CHECK( props.H0  == Approx(-1.207470e+06) );
            CHECK( props.V0  == Approx(expectedV0Calcite) );
            CHECK( props.VT0 == Approx(0.00000000000) );
            CHECK( props.VP0 == Approx(0.00000000000) );
            CHECK( props.Cp0 == Approx( 8.337073e+01) );
        }
    }

    WHEN("Constructing ThermoFunDatabase using ThermoFunDatabase::fromFiles")
    {
        auto const db = ThermoFunDatabase::fromFiles({aq17path, cemdata18path});

        //--------------------------------------------------------------------------------------------------
        // Testing attributes and thermodynamic properties of H2O@, which was replaced by
        //--------------------------------------------------------------------------------------------------
        species = db.species().get("H2O@");
        CHECK( species.formula().equivalent("H2O") );
        CHECK( species.substance() == "H2O  l" ); // instead of Water HGK
        CHECK( species.aggregateState() == AggregateState::Aqueous );
        CHECK( species.charge() == 0 );
        CHECK( species.molarMass() == Approx(0.0180153) );

        props = species.standardThermoProps(T, P);
        CHECK( props.G0  == Approx(-2.371817e+05) );
        CHECK( props.H0  == Approx(-2.858310e+05) );
        CHECK( props.V0  == Approx( 1.806862e-05) );
        CHECK( props.VT0 == Approx(0.00000000000) );
        CHECK( props.VP0 == Approx(0.00000000000) );
        CHECK( props.Cp0 == Approx( 7.532758e+01) );

        //--------------------------------------------------------------------------------------------------
        // Testing attributes and thermodynamic properties of Fe-hemicarbonate
        //   Note: Applicable when cemdata18 was attached with ThermoFunDatabase::fromFiles
        //--------------------------------------------------------------------------------------------------

        species = db.species().get("Fe-hemicarbonate");
        CHECK( species.formula().equivalent("Ca3O3Fe2O3(CaCO3)0.5(CaO2H2)0.5(H2O)9.5") );
        CHECK( species.substance() == "Fe-hemicarbonate" );
        CHECK( species.aggregateState() == AggregateState::CrystallineSolid );
        CHECK( species.charge() == 0 );
        CHECK( species.molarMass() == Approx(0.5861556005) );

        props = species.standardThermoProps(T, P);
        CHECK( props.G0  == Approx(-5952868.4) );
        CHECK( props.H0  == Approx(-6581020.3408304) );
        CHECK( props.V0  == Approx(27.33930015564e-05) );
        CHECK( props.VT0 == Approx(0.00000000000) );
        CHECK( props.VP0 == Approx(0.00000000000) );
        CHECK( props.Cp0 == Approx(841.18804931641) );
    }

    CHECK_THROWS( ThermoFunDatabase("not-a-valid-file-name") );
    CHECK_THROWS( ThermoFunDatabase::withName("not-a-valid-file-name") );
    CHECK_THROWS( ThermoFunDatabase::fromFile("not-a-valid-file-name") );
}

TEST_CASE("Testing standard properties of gases in ThermoFunDatabase", "[ThermoFunDatabase]")
{
    // Reaktoro adds RT ln(P/Pr) and RT ln(phi) of a gas in its activity models. So G0 of a gas must not depend on P,
    // also for a gas with a fluid equation of state (CO2 in aq17 has CORK). ThermoFun 2.0 adds both terms by default.
    ThermoFunDatabase::disableLogging();
    const auto db = ThermoFunDatabase("aq17");
    const auto species = db.species().get("CO2");
    const auto T = 473.15;
    const auto G0at1bar = species.standardThermoProps(T, 1.0e5).G0;
    CHECK( species.standardThermoProps(T, 1.0e7).G0 == Approx(G0at1bar) );
    CHECK( species.standardThermoProps(T, 1.0e8).G0 == Approx(G0at1bar) );
}

#ifdef THERMOFUN_VOLUME_SI
TEST_CASE("Testing derivatives of standard properties in ThermoFunDatabase", "[ThermoFunDatabase]")
{
    // ThermoFun 2.0 and newer give the derivatives of its values with respect to T and P. They must be in the gradient
    // of the real values when T or P is seeded (for example, in an equilibrium calculation with unknown T or P).
    ThermoFunDatabase::disableLogging();
    const auto db = ThermoFunDatabase("aq17");
    const auto T0 = 473.15;
    const auto P0 = 5.0e6;
    const auto dT = 1.0e-3;
    const auto dP = 1.0e2;
    for(auto name : {"Ca+2", "Calcite", "H2O@", "CO2"})
    {
        INFO("species: " << name);
        const auto species = db.species().get(name);
        const auto value = [&](double T, double P) { return species.standardThermoProps(T, P); };

        real T = T0;
        real P = P0;
        autodiff::seed(T);
        auto props = species.standardThermoProps(T, P);
        CHECK( grad(props.G0) == Approx((value(T0 + dT, P0).G0 - value(T0 - dT, P0).G0).val() / (2*dT)) );
        CHECK( grad(props.H0) == Approx((value(T0 + dT, P0).H0 - value(T0 - dT, P0).H0).val() / (2*dT)) );
        CHECK( grad(props.H0) == Approx(props.Cp0.val()) );
        autodiff::unseed(T);

        autodiff::seed(P);
        props = species.standardThermoProps(T, P);
        CHECK( grad(props.G0) == Approx((value(T0, P0 + dP).G0 - value(T0, P0 - dP).G0).val() / (2*dP)).margin(1e-12) );
        CHECK( grad(props.G0) == Approx(props.V0.val()).margin(1e-12) ); // V0 = 0 for a gas, and so is dG0/dP
        autodiff::unseed(P);
    }
}
#endif
