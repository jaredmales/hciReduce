/** \file HCISNRMap.hpp
 * \brief Reads the source metadata and aperture measurements of an hciAnalyze FITS map.
 */

#ifndef HCISNRMap_hpp
#define HCISNRMap_hpp

#include <array>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include <fitsio.h>

namespace hcireduce
{

/// One resolved source in the unflipped, zero-based FITS pixel coordinates.
struct HCISNRSource
{
    std::string m_name;                     ///< Source identifier from the SNR column or its group and index.
    float m_x{ 0 };                         ///< Center along the first FITS axis.
    float m_y{ 0 };                         ///< Center along the second FITS axis.
    std::optional<float> m_exclusionRadius; ///< Noise mask radius including the half-pixel buffer, when available.
    bool m_isFake{ false };                 ///< True for an identified injected planet.
    std::optional<float> m_positionAngle;   ///< Resolved position angle in degrees east of north.
    std::optional<float> m_separation;      ///< Resolved separation from the image center in pixels.
};

/// An open hciAnalyze image or cube with metadata shared by its planes.
class HCISNRMap
{
  private:
    /// Close a retained CFITSIO file handle.
    struct CloseFits
    {
        /// Close the file without propagating cleanup errors.
        void operator()( fitsfile *file /**< [in] handle to close */ ) const;
    };

    /// Construct an empty map while opening its FITS product.
    HCISNRMap() = default;

    std::unique_ptr<fitsfile, CloseFits> m_file; ///< Owned handle for reading raw SNR pixel values.
    std::array<long, 3> m_axes{ 0, 0, 1 };       ///< X, Y, and plane sizes in FITS order.
    float m_apertureRadius{ 0 };                 ///< Configured measurement radius before the pixel inclusion buffer.
    std::vector<HCISNRSource> m_sources;         ///< Source positions, with planets followed by fakes.
    std::vector<std::string> m_captions;         ///< Reduction mode caption for each plane when available.

  public:
    /// Open a local hciAnalyze map, returning empty for an unreadable or unrelated image.
    static std::optional<HCISNRMap> open( const std::string &path /**< [in] absolute local FITS path */ );

    /// Return the map height in pixels.
    long height() const;

    /// Return the number of planes in the file.
    long planeCount() const;

    /// Return the measured aperture radius including the half-pixel buffer.
    float apertureRadius() const;

    /// Return the positions and names of the measured sources.
    const std::vector<HCISNRSource> &sources() const;

    /// Return the reduction caption for a plane, or an empty string if its mode is unknown.
    std::string modeCaption( std::uint32_t plane /**< [in] zero-based plane within this FITS file */ ) const;

    /// Find the highest finite SNR in every source aperture.
    std::vector<float> apertureSNR( std::uint32_t plane /**< [in] zero-based plane within this FITS file */ ) const;
};

} // namespace hcireduce

#endif // HCISNRMap_hpp
