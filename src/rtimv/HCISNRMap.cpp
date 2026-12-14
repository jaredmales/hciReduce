/** \file HCISNRMap.cpp
 * \brief Reads hciAnalyze source positions, reduction modes, and finite aperture maxima.
 */

#include "HCISNRMap.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <format>
#include <limits>
#include <string_view>

namespace hcireduce
{
namespace
{

/// Pixel inclusion buffer used by hciAnalyze for both noise masks and SNR apertures.
constexpr float pixelBuffer = 0.5F;

/// Read a FITS string, including any CONTINUE cards.
std::string readString( fitsfile *file /**< [in] open FITS file */,
                        const char *key /**< [in] header keyword without a HIERARCH prefix */ )
{
    int status = 0;
    char *value = nullptr;
    fits_read_key_longstr( file, key, &value, nullptr, &status );
    const auto release = []( char *buffer )
    {
        int freeStatus = 0;
        fits_free_memory( buffer, &freeStatus );
    };
    const std::unique_ptr<char, decltype( release )> owned( value, release );
    return status == 0 && owned ? std::string( owned.get() ) : std::string{};
}

/// Trim the padding in a FITS card or one of its comma-delimited fields.
std::string_view trim( std::string_view value /**< [in] padded field */ )
{
    constexpr std::string_view spaces{ " \t\r\n" };
    const auto first = value.find_first_not_of( spaces );
    return first == std::string_view::npos ? std::string_view{}
                                           : value.substr( first, value.find_last_not_of( spaces ) - first + 1 );
}

/// Split a FITS vector into trimmed fields in source order.
std::vector<std::string_view> fields( std::string_view value /**< [in] storage backing the returned views */ )
{
    std::vector<std::string_view> result;
    while( !value.empty() )
    {
        const auto comma = value.find( ',' );
        result.push_back( trim( value.substr( 0, comma ) ) );
        if( comma == std::string_view::npos )
        {
            break;
        }
        value.remove_prefix( comma + 1 );
    }
    return result;
}

/// Read a numeric FITS vector, returning an empty vector for a missing or invalid card.
std::vector<float> readVector( fitsfile *file /**< [in] open FITS file */, const char *key /**< [in] header keyword */ )
{
    const std::string value = readString( file, key );
    std::vector<float> result;
    for( const auto field : fields( value ) )
    {
        if( field.empty() )
        {
            return {};
        }
        float number = 0;
        const auto end = field.data() + field.size();
        const auto parsed = std::from_chars( field.data(), end, number );
        if( parsed.ec != std::errc{} || parsed.ptr != end )
        {
            return {};
        }
        result.push_back( number );
    }
    return result;
}

/// Read the positive radius used by hciAnalyze, including in earlier SNR products.
float readAperture( fitsfile *file /**< [in] open FITS file */ )
{
    for( const char *key : { "HCIA SNR APERTURE RADIUS", "SNRAPER", "HCIA CONFIG SNR APERTURE R" } )
    {
        float radius = 0;
        int status = 0;
        fits_read_key( file, TFLOAT, key, &radius, nullptr, &status );
        if( status == 0 )
        {
            return radius;
        }
    }
    return 0;
}

/// Append sources from parallel FITS coordinates, mask radii, source geometry, and SNR column names.
void readSources( std::vector<HCISNRSource> &result, /**< [in,out] accumulated sources */
                  fitsfile *file,                    /**< [in] open FITS file */
                  const char *xKey,                  /**< [in] first-axis positions keyword */
                  const char *yKey,                  /**< [in] second-axis positions keyword */
                  const char *radiiKey,              /**< [in] resolved exclusion radii keyword */
                  const char *paKey,                 /**< [in] position angles keyword */
                  const char *sepKey,                /**< [in] separations keyword */
                  const char *namesKey,              /**< [in] SNR column names keyword */
                  std::string_view group /**< [in] planet, fake, or source for legacy mixed lists */ )
{
    const auto xs = readVector( file, xKey );
    const auto ys = readVector( file, yKey );
    if( xs.empty() || xs.size() != ys.size() )
    {
        return;
    }

    const auto radii = readVector( file, radiiKey );
    const auto angles = readVector( file, paKey );
    const auto separations = readVector( file, sepKey );
    const std::string names = readString( file, namesKey );
    const auto columns = fields( names );
    for( std::size_t index = 0; index < xs.size(); ++index )
    {
        if( !std::isfinite( xs[index] ) || !std::isfinite( ys[index] ) )
        {
            continue;
        }
        std::string name = columns.size() == xs.size() && !columns[index].empty()
                               ? std::string( columns[index] )
                               : std::format( "{}_{}", group, index );
        if( name.ends_with( "_snr" ) )
        {
            name.resize( name.size() - 4 );
        }
        const auto sourceValue = [&]( const std::vector<float> &values ) -> std::optional<float>
        {
            if( values.size() == xs.size() && std::isfinite( values[index] ) )
            {
                return values[index];
            }
            return std::nullopt;
        };
        std::optional<float> exclusionRadius;
        if( const auto radius = sourceValue( radii ); radius && *radius >= 0 )
        {
            exclusionRadius = *radius + pixelBuffer;
        }
        const bool isFake = group == "fake" || ( group == "source" && name.starts_with( "fake_" ) );
        result.push_back( { std::move( name ),
                            xs[index],
                            ys[index],
                            exclusionRadius,
                            isFake,
                            sourceValue( angles ),
                            sourceValue( separations ) } );
    }
}

/// Format plane captions from the reduction mode vector inherited by hciAnalyze.
std::vector<std::string> readCaptions( fitsfile *file, /**< [in] open FITS file */
                                       long planes /**< [in] plane count in the FITS file */ )
{
    auto modes = readVector( file, "P4 MODE FRACTIONS" );
    if( modes.empty() )
    {
        modes = readVector( file, "P4MODFR" );
    }
    const bool p4 = !modes.empty();
    bool fractional = p4;
    if( !p4 )
    {
        modes = readVector( file, "NMODES" );
        if( modes.empty() )
        {
            modes = readVector( file, "FRACT NMODES" );
            fractional = true;
        }
    }
    if( modes.size() != static_cast<std::size_t>( planes ) )
    {
        return {};
    }

    std::vector<std::string> captions;
    captions.reserve( modes.size() );
    for( const float mode : modes )
    {
        if( !std::isfinite( mode ) || mode < 0 )
        {
            captions.emplace_back();
        }
        else if( fractional )
        {
            captions.push_back( std::format( "{}: mode fraction {}", p4 ? "P4" : "KLIP", mode ) );
        }
        else
        {
            captions.push_back( std::format( "KLIP: {} modes", mode ) );
        }
    }
    return captions;
}

/// Read an aperture's bounding box and find its finite, signed maximum.
float apertureMaximum( fitsfile *file,                  /**< [in] open FITS file */
                       const std::array<long, 3> &axes, /**< [in] FITS image dimensions */
                       const HCISNRSource &source,      /**< [in] aperture center */
                       float radius,                    /**< [in] radius including the pixel buffer */
                       std::uint32_t plane /**< [in] zero-based FITS plane */ )
{
    const double x0 = std::max( 0.0, std::floor( static_cast<double>( source.m_x ) - radius ) );
    const double y0 = std::max( 0.0, std::floor( static_cast<double>( source.m_y ) - radius ) );
    const double x1 =
        std::min( static_cast<double>( axes[0] - 1 ), std::ceil( static_cast<double>( source.m_x ) + radius ) );
    const double y1 =
        std::min( static_cast<double>( axes[1] - 1 ), std::ceil( static_cast<double>( source.m_y ) + radius ) );
    const float missing = std::numeric_limits<float>::quiet_NaN();
    if( x0 > x1 || y0 > y1 )
    {
        return missing;
    }

    long first[]{ static_cast<long>( x0 ) + 1, static_cast<long>( y0 ) + 1, static_cast<long>( plane ) + 1 };
    long last[]{ static_cast<long>( x1 ) + 1, static_cast<long>( y1 ) + 1, first[2] };
    long stride[]{ 1, 1, 1 };
    const auto width = static_cast<std::size_t>( last[0] - first[0] + 1 );
    const auto height = static_cast<std::size_t>( last[1] - first[1] + 1 );
    std::vector<float> values( width * height );
    float nullValue = missing;
    int status = 0;
    int hasNull = 0;
    fits_read_subset( file, TFLOAT, first, last, stride, &nullValue, values.data(), &hasNull, &status );
    if( status != 0 )
    {
        return missing;
    }

    float maximum = -std::numeric_limits<float>::infinity();
    for( std::size_t row = 0; row < height; ++row )
    {
        const float dy = static_cast<float>( y0 + row ) - source.m_y;
        for( std::size_t column = 0; column < width; ++column )
        {
            const float value = values[row * width + column];
            const float dx = static_cast<float>( x0 + column ) - source.m_x;
            // Match the float distance comparison used by hciAnalyze's aperture mask.
            const float distance = std::sqrt( std::pow( dx, 2 ) + std::pow( dy, 2 ) );
            if( std::isfinite( value ) && distance <= radius )
            {
                maximum = std::max( maximum, value );
            }
        }
    }
    return std::isfinite( maximum ) ? maximum : missing;
}

} // namespace

void HCISNRMap::CloseFits::operator()( fitsfile *file ) const
{
    int status = 0;
    fits_close_file( file, &status );
}

std::optional<HCISNRMap> HCISNRMap::open( const std::string &path )
{
    HCISNRMap map;
    fitsfile *file = nullptr;
    int status = 0;
    fits_open_diskfile( &file, path.c_str(), READONLY, &status );
    map.m_file.reset( file );
    if( status != 0 || trim( readString( file, "HCIANAL" ) ) != "hciAnalyze" )
    {
        return std::nullopt;
    }

    int dimensions = 0;
    fits_get_img_dim( file, &dimensions, &status );
    fits_get_img_size( file, dimensions == 3 ? 3 : 2, map.m_axes.data(), &status );
    if( status != 0 || ( dimensions != 2 && dimensions != 3 ) ||
        std::any_of( map.m_axes.begin(), map.m_axes.end(), []( long axis ) { return axis < 1; } ) )
    {
        return std::nullopt;
    }
    map.m_apertureRadius = readAperture( file );
    if( !std::isfinite( map.m_apertureRadius ) || map.m_apertureRadius <= 0 )
    {
        return std::nullopt;
    }

    readSources( map.m_sources,
                 file,
                 "HCIA PLANET X",
                 "HCIA PLANET Y",
                 "HCIA PLANET EXCLUSION RADIUS",
                 "HCIA PLANET POSITION ANGLE",
                 "HCIA PLANET SEPARATION",
                 "HCIA PLANET SNR COLUMNS",
                 "planet" );
    readSources( map.m_sources,
                 file,
                 "HCIA FAKE X",
                 "HCIA FAKE Y",
                 "HCIA FAKE EXCLUSION RADIUS",
                 "HCIA FAKE POSITION ANGLE",
                 "HCIA FAKE SEPARATION",
                 "HCIA FAKE SNR COLUMNS",
                 "fake" );
    if( map.m_sources.empty() )
    {
        readSources( map.m_sources, file, "HCIXS", "HCIYS", "HCIRADS", "HCIPAS", "HCISEPS", "HCICOLS", "source" );
    }
    map.m_captions = readCaptions( file, map.planeCount() );
    return map;
}

long HCISNRMap::height() const
{
    return m_axes[1];
}

long HCISNRMap::planeCount() const
{
    return m_axes[2];
}

float HCISNRMap::apertureRadius() const
{
    return m_apertureRadius + pixelBuffer;
}

const std::vector<HCISNRSource> &HCISNRMap::sources() const
{
    return m_sources;
}

std::string HCISNRMap::modeCaption( std::uint32_t plane ) const
{
    return plane < m_captions.size() ? m_captions[plane] : std::string{};
}

std::vector<float> HCISNRMap::apertureSNR( std::uint32_t plane ) const
{
    if( plane >= static_cast<std::uint64_t>( planeCount() ) )
    {
        return {};
    }
    std::vector<float> snr;
    snr.reserve( m_sources.size() );
    for( const auto &source : m_sources )
    {
        snr.push_back( apertureMaximum( m_file.get(), m_axes, source, apertureRadius(), plane ) );
    }
    return snr;
}

} // namespace hcireduce
