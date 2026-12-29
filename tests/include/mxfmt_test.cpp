/** \file mxfmt_test.cpp
 * \brief Tests for the mxfmt text formatting selection.
 */

#include "../catch2/catch.hpp"

#include <iterator>
#include <string>

#include "../../include/mxfmt.hpp"

/** \defgroup mxfmt_unit_tests Text Formatting Unit Tests
 * \ingroup unit_tests
 */

/// Test formatting through the mx::fmt namespace
/**
 * Verifies that the functions provided by mxfmt.hpp behave the same whichever library is selected.
 *
 * \ingroup mxfmt_unit_tests
 */
TEST_CASE( "Test formatting through the mx::fmt namespace", "[mxfmt]" )
{
    SECTION( "format" )
    {
        REQUIRE( mx::fmt::format( "{}/psd_{}_{}.binv", "dir", 1, -2 ) == "dir/psd_1_-2.binv" );
        REQUIRE( mx::fmt::format( "{:{}}|", "ab", 5 ) == "ab   |" );
    }

    SECTION( "format_to and format_to_n" )
    {
        std::string full;
        mx::fmt::format_to( std::back_inserter( full ), "{}-{}", 12, 34 );
        REQUIRE( full == "12-34" );

        std::string truncated;
        mx::fmt::format_to_n( std::back_inserter( truncated ), 3, "{}-{}", 12, 34 );
        REQUIRE( truncated == "12-" );
    }

    SECTION( "formatted_size" )
    {
        REQUIRE( mx::fmt::formatted_size( "{}-{}", 12, 34 ) == 5 );
    }

    SECTION( "vformat and vformat_to" )
    {
        int value = 7;
        REQUIRE( mx::fmt::vformat( "v{}", mx::fmt::make_format_args( value ) ) == "v7" );

        std::string out;
        mx::fmt::vformat_to( std::back_inserter( out ), "v{}", mx::fmt::make_format_args( value ) );
        REQUIRE( out == "v7" );
    }
}
