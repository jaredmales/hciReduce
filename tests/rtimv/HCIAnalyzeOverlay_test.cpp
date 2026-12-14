/** \file HCIAnalyzeOverlay_test.cpp
 * \brief Integration checks for the hciAnalyze overlay loaded through the rtimv plugin interface.
 */

#include "../catch2/catch.hpp"

#include <iostream>
#include <limits>
#include <set>
#include <sstream>
#include <tuple>

#include <QApplication>
#include <QFont>
#include <QGraphicsEllipseItem>
#include <QGraphicsPixmapItem>
#include <QMouseEvent>
#include <QPluginLoader>
#include <QScopeGuard>
#include <QScrollBar>
#include <QTemporaryDir>
#include <QTextEdit>
#include <QTimer>

#include <fitsio.h>
#include <rtimv/rtimvInterfaces.hpp>

#ifdef __DOXY_ONLY__
#include "../../src/rtimv/HCIAnalyzeOverlay.hpp"
#endif

/// \cond HCIAnalyzeOverlay_test_helpers
/// Reproduce the viewer's image-state interface without a live backend.
class OverlayTestView : public rtimvGraphicsView, public rtimvImageStateProvider
{
    Q_OBJECT
    Q_INTERFACES( rtimvImageStateProvider )

  public:
    rtimv::imageState m_state;  ///< Source and displayed plane set by the test.
    int m_backgroundAlpha{ 0 }; ///< Opacity that the simulated font luminance method applies.

    /// Return the current simulated display state.
    rtimv::imageState imageState() const override
    {
        return m_state;
    }

    /// Apply simulated image-dependent opacity through rtimv's invokable method.
    Q_INVOKABLE void mtxTry_fontLuminance( QTextEdit *text, /**< [in,out] overlay text widget */
                                           bool /**< [in] diagnostic flag, unused in the test */ )
    {
        text->setTextBackgroundColor( QColor( 0, 0, 0, m_backgroundAlpha ) );
    }
};

/// Write a small asymmetric SNR cube with two sources and different measurements per plane.
void writeSNRMap( const std::string &path, /**< [in] temporary output file */
                  bool p4, /**< [in] use P4 fractions and grouped cards, or KLIP and the previous cards */
                  const char *legacyRadii = nullptr /**< [in] optional KLIP exclusion radii */ )
{
    constexpr long width = 14;
    constexpr long height = 10;
    long axes[]{ width, height, 2 };
    std::vector<float> pixels( 2 * width * height, std::numeric_limits<float>::quiet_NaN() );
    pixels[2 * width + 4] = -4;
    pixels[4 * width + 4] = -2;  // Inside the half-pixel buffer.
    pixels[1 * width + 3] = 100; // In the bounding box, outside the circular aperture.
    pixels[6 * width + 10] = 7.5F;
    pixels[7 * width + 10] = std::numeric_limits<float>::infinity();
    pixels[width * height + 2 * width + 4] = 3.25F;

    int status = 0;
    fitsfile *file = nullptr;
    fits_create_file( &file, path.c_str(), &status );
    REQUIRE( status == 0 );
    fits_create_img( file, FLOAT_IMG, 3, axes, &status );
    fits_write_img( file, TFLOAT, 1, pixels.size(), pixels.data(), &status );
    fits_write_key_longstr( file, "HCIANAL", "hciAnalyze", nullptr, &status );
    float radius = 1;
    fits_write_key( file, TFLOAT, p4 ? "HCIA SNR APERTURE RADIUS" : "SNRAPER", &radius, nullptr, &status );
    if( p4 )
    {
        fits_write_key_longstr( file, "HCIA PLANET X", "4", nullptr, &status );
        fits_write_key_longstr( file, "HCIA PLANET Y", "2.5", nullptr, &status );
        fits_write_key_longstr( file, "HCIA PLANET EXCLUSION RADIUS", "4", nullptr, &status );
        fits_write_key_longstr( file, "HCIA PLANET POSITION ANGLE", "261", nullptr, &status );
        fits_write_key_longstr( file, "HCIA PLANET SEPARATION", "13", nullptr, &status );
        fits_write_key_longstr( file, "HCIA FAKE X", "10", nullptr, &status );
        fits_write_key_longstr( file, "HCIA FAKE Y", "6", nullptr, &status );
        fits_write_key_longstr( file, "HCIA FAKE EXCLUSION RADIUS", "3.5", nullptr, &status );
        fits_write_key_longstr( file, "HCIA FAKE POSITION ANGLE", "42.5", nullptr, &status );
        fits_write_key_longstr( file, "HCIA FAKE SEPARATION", "20.5", nullptr, &status );
        fits_write_key_longstr( file,
                                "P4 MODE FRACTIONS",
                                "0.1000000014901161194000000000,0.2000000029802322388000000000",
                                nullptr,
                                &status );
    }
    else
    {
        fits_write_key_longstr( file, "NMODES", "250,500", nullptr, &status );
        fits_write_key_longstr( file, "HCIXS", "4,10", nullptr, &status );
        fits_write_key_longstr( file, "HCIYS", "2.5,6", nullptr, &status );
        if( legacyRadii )
        {
            fits_write_key_longstr( file, "HCICOLS", "planet_0_snr,fake_1_snr", nullptr, &status );
            fits_write_key_longstr( file, "HCIPAS", "0,123.5", nullptr, &status );
            fits_write_key_longstr( file, "HCISEPS", "9,16", nullptr, &status );
            fits_write_key_longstr( file, "HCIRADS", legacyRadii, nullptr, &status );
        }
    }
    const int writeStatus = status;
    status = 0;
    fits_close_file( file, &status );
    REQUIRE( writeStatus == 0 );
    REQUIRE( status == 0 );
}

/// Collect the source label strings from the view.
std::set<std::string> sourceLabels( const rtimvGraphicsView &view /**< [in] overlay view */ )
{
    std::set<std::string> labels;
    for( const auto *label : view.findChildren<QTextEdit *>( "hciAnalyzeSourceLabel", Qt::FindDirectChildrenOnly ) )
    {
        labels.insert( label->toPlainText().toStdString() );
    }
    return labels;
}

/// Read the formatting applied to existing text.
QTextCharFormat firstCharacterFormat( const QTextEdit &text /**< [in] overlay text widget */ )
{
    QTextCursor cursor( text.document() );
    cursor.movePosition( QTextCursor::NextCharacter );
    return cursor.charFormat();
}
/// \endcond

/** \brief Verify HCIAnalyzeOverlay::attachOverlay honors verbose logging and updateOverlay draws both masks
 * with numeric labels that HCIAnalyzeOverlay::layoutText expands under the pointer.
 * \ingroup hciAnalyze_unit_tests
 */
TEST_CASE( "rtimv hciAnalyze overlay follows the displayed FITS plane", "[hciAnalyze][rtimv]" )
{
    int argc = 1;
    char appName[] = "hciAnalyzeRtimvTest";
    char *argv[]{ appName, nullptr };
    QApplication application( argc, argv );
    QTemporaryDir directory;
    REQUIRE( directory.isValid() );
    const auto p4Path = directory.filePath( "p4_snr.fits" ).toStdString();
    const auto klipPath = directory.filePath( "klip_snr.fits" ).toStdString();
    const auto fallbackPath = directory.filePath( "fallback_snr.fits" ).toStdString();
    writeSNRMap( p4Path, true );
    writeSNRMap( klipPath, false, "1,0" ); // Equal to the aperture for the planet and smaller for the fake.
    writeSNRMap( fallbackPath, false );

    QGraphicsScene scene;
    OverlayTestView view;
    view.setScene( &scene );
    view.resize( 640, 480 );
    view.scale( 16, 16 );
    view.statusTextFontColor( "#537bb3" );
    QPluginLoader loader( HCIREDUCE_OVERLAY_PATH );
    auto *overlay = qobject_cast<rtimvOverlayInterface *>( loader.instance() );
    INFO( loader.errorString().toStdString() );
    REQUIRE( overlay != nullptr );
    const auto unload = qScopeGuard( [&loader]() { loader.unload(); } );
    overlay->setImageStateProvider( &view );
    rtimvOverlayAccess access;
    access.m_mainWindowObject = &view;
    access.m_graphicsView = &view;
    mx::app::appConfigurator config;
    const bool verbose = GENERATE( false, true );
    overlay->setPluginLogVerbose( verbose );
    std::ostringstream messages;
    int result;
    {
        auto *original = std::cout.rdbuf( messages.rdbuf() );
        const auto restore = qScopeGuard( [original]() { std::cout.rdbuf( original ); } );
        result = overlay->attachOverlay( access, config );
    }
    REQUIRE( result == 0 );
    REQUIRE( messages.str() ==
             ( verbose ? overlay->formatPluginLogMessage( "enabling hciAnalyze SNR overlay" ) + "\n" : "" ) );
    const auto *caption = view.findChild<QTextEdit *>( "hciAnalyzeModeCaption", Qt::FindDirectChildrenOnly );
    REQUIRE( caption != nullptr );
    auto *image = scene.addPixmap( QPixmap() );
    view.show();
    QApplication::processEvents();

    const auto pointAt = [&view]( QPointF center )
    {
        const auto pos = view.mapFromScene( center );
        CAPTURE( center.x(), center.y(), pos.x(), pos.y() );
        REQUIRE( view.viewport()->rect().contains( pos ) );
        QMouseEvent move( QEvent::MouseMove,
                          pos,
                          view.viewport()->mapToGlobal( pos ),
                          Qt::NoButton,
                          Qt::NoButton,
                          Qt::NoModifier );
        QApplication::sendEvent( view.viewport(), &move );
        QApplication::processEvents();
    };

    const auto drawFrame = [image]( const QColor &color )
    {
        QPixmap frame( 14, 10 );
        frame.fill( color );
        image->setPixmap( frame );
        QApplication::processEvents();
    };

    view.m_state.m_sources[rtimv::imageState::main].m_fitsPath = p4Path;
    view.m_state.m_cube.m_planeCount = 2;
    drawFrame( Qt::black );
    REQUIRE( caption->toPlainText().toStdString() == "P4: mode fraction 0.1" );
    const QPoint captionPosition( 8, 8 );
    REQUIRE( caption->pos() == captionPosition );
    REQUIRE( sourceLabels( view ) == std::set<std::string>{ "7.50", "-2.00" } );
    const QFont viewFont = view.font();
    if( viewFont.pixelSize() > 0 )
    {
        REQUIRE( caption->font().pixelSize() == qRound( 1.75 * viewFont.pixelSize() ) );
    }
    else
    {
        REQUIRE( caption->font().pointSizeF() == Approx( 1.75 * viewFont.pointSizeF() ) );
    }
    const QColor textColor( view.statusTextFontColor() );
    const QColor fakeColor( Qt::yellow );
    REQUIRE( firstCharacterFormat( *caption ).foreground().color() == textColor );
    REQUIRE( firstCharacterFormat( *caption ).background().color().alpha() == 0 );
    const auto labels = view.findChildren<QTextEdit *>( "hciAnalyzeSourceLabel", Qt::FindDirectChildrenOnly );
    REQUIRE( labels.size() == 2 );
    for( const auto *label : labels )
    {
        REQUIRE( label->font() == caption->font() );
        const QColor expected = label->toPlainText() == "7.50" ? fakeColor : textColor;
        REQUIRE( firstCharacterFormat( *label ).foreground().color() == expected );
        REQUIRE( firstCharacterFormat( *label ).background().color().alpha() == 0 );
    }
    using Circles = std::multiset<std::tuple<double, double, double>>; // Center x, center y, diameter.
    const auto checkCircles = [&]( const Circles &expectedExclusions, bool identified = true )
    {
        Circles apertures;
        Circles exclusions;
        for( auto *item : scene.items() )
        {
            if( const auto *circle = dynamic_cast<QGraphicsEllipseItem *>( item ) )
            {
                const auto center = circle->rect().center();
                const double diameter = circle->rect().width();
                REQUIRE( circle->rect().height() == diameter );
                REQUIRE( circle->pen().color() == ( identified && center.x() == 10.5 ? fakeColor : textColor ) );
                REQUIRE( circle->pen().isCosmetic() );
                if( circle->pen().style() == Qt::SolidLine )
                {
                    REQUIRE( circle->pen().widthF() == 3 );
                    apertures.emplace( center.x(), center.y(), diameter );
                }
                else
                {
                    REQUIRE( circle->pen().style() == Qt::DashLine );
                    REQUIRE( circle->pen().widthF() == 2 );
                    exclusions.emplace( center.x(), center.y(), diameter );
                }
            }
        }
        REQUIRE( apertures == Circles{ { 4.5, 7, 3 }, { 10.5, 3.5, 3 } } );
        REQUIRE( exclusions == expectedExclusions );
    };
    checkCircles( { { 4.5, 7, 9 }, { 10.5, 3.5, 8 } } );

    view.m_backgroundAlpha = 125;
    drawFrame( Qt::white );
    REQUIRE( firstCharacterFormat( *caption ).background().color().alpha() == 125 );
    for( const auto *label : labels )
    {
        REQUIRE( firstCharacterFormat( *label ).background().color().alpha() == 125 );
        REQUIRE_FALSE( label->textCursor().hasSelection() );
    }
    REQUIRE_FALSE( caption->textCursor().hasSelection() );

    // Both positions are in the overlapping exclusion masks, on opposite sides of the midpoint.
    pointAt( { 7.25, 5.25 } );
    REQUIRE( sourceLabels( view ) ==
             std::set<std::string>{ "Planet 0\nPA  261.0°\nSep  13.0 px\nSNR  -2.00", "7.50" } );
    pointAt( { 7.75, 5.25 } );
    REQUIRE( sourceLabels( view ) == std::set<std::string>{ "-2.00", "Fake 0\nPA  42.5°\nSep  20.5 px\nSNR  7.50" } );

    // Pan the fake near the bottom-right corner so its details must move left and up.
    view.setSceneRect( -100, -100, 200, 200 );
    QApplication::processEvents();
    view.centerOn( -5, -8 );
    QApplication::processEvents();
    pointAt( { 13.5, 3.5 } ); // Inside the fake exclusion circle but outside the aperture.
    REQUIRE( sourceLabels( view ) == std::set<std::string>{ "-2.00", "Fake 0\nPA  42.5°\nSep  20.5 px\nSNR  7.50" } );
    for( const auto *label : labels )
    {
        if( label->toPlainText().startsWith( "Fake" ) )
        {
            REQUIRE( firstCharacterFormat( *label ).foreground().color() == fakeColor );
            REQUIRE( firstCharacterFormat( *label ).background().color().alpha() == 125 );
            REQUIRE( label->testAttribute( Qt::WA_TransparentForMouseEvents ) );
            REQUIRE( view.viewport()->geometry().contains( label->geometry() ) );
            REQUIRE( label->geometry().right() < view.viewport()->x() + view.mapFromScene( 6.5, 3.5 ).x() );
            REQUIRE( label->verticalScrollBar()->maximum() == 0 );
            REQUIRE( label->horizontalScrollBar()->maximum() == 0 );
        }
    }
    view.m_state.m_cube.m_plane = 1;
    drawFrame( Qt::gray );
    REQUIRE( sourceLabels( view ) == std::set<std::string>{ "3.25", "Fake 0\nPA  42.5°\nSep  20.5 px\nSNR  n/a" } );
    QEvent leave( QEvent::Leave );
    QApplication::sendEvent( &view, &leave );
    REQUIRE( sourceLabels( view ) == std::set<std::string>{ "3.25", "n/a" } );
    view.m_state.m_cube.m_plane = 0;
    drawFrame( Qt::gray );
    pointAt( { 10.5, 3.5 } );
    view.setSceneRect( 0, 0, 1024, 1024 );
    view.scale( 2, 2 );
    view.centerOn( 512, 512 );
    QApplication::processEvents();
    REQUIRE( caption->pos() == captionPosition );
    REQUIRE( sourceLabels( view ) == std::set<std::string>{ "7.50", "-2.00" } );
    for( const auto *label : labels )
    {
        const QPointF anchor = label->toPlainText() == "-2.00" ? QPointF( 10, 7 ) : QPointF( 15.5, 3.5 );
        REQUIRE( label->pos() == view.viewport()->pos() + view.mapFromScene( anchor ) );
    }

    view.m_state.m_cube.m_plane = 1;
    drawFrame( Qt::gray );
    REQUIRE( caption->toPlainText().toStdString() == "P4: mode fraction 0.2" );
    REQUIRE( sourceLabels( view ) == std::set<std::string>{ "n/a", "3.25" } );

    view.m_state.m_sources[rtimv::imageState::main].m_fitsPath = fallbackPath;
    view.centerOn( 10, 7 );
    drawFrame( Qt::black );
    checkCircles( {}, false );
    pointAt( { 10.5, 3.5 } );
    REQUIRE( sourceLabels( view ) == std::set<std::string>{ "3.25", "Source 1\nPA  n/a\nSep  n/a\nSNR  n/a" } );

    view.m_state.m_sources[rtimv::imageState::main].m_fitsPath = klipPath;
    drawFrame( Qt::black );
    checkCircles( { { 10.5, 3.5, 1 } } );
    REQUIRE( sourceLabels( view ) == std::set<std::string>{ "3.25", "Fake 1\nPA  123.5°\nSep  16.0 px\nSNR  n/a" } );
    pointAt( { 8, 3.5 } );
    for( const auto *label : view.findChildren<QTextEdit *>( "hciAnalyzeSourceLabel", Qt::FindDirectChildrenOnly ) )
    {
        const bool isFake = label->toPlainText() == "n/a";
        REQUIRE( firstCharacterFormat( *label ).foreground().color() == ( isFake ? fakeColor : textColor ) );
        const QPointF anchor = isFake ? QPointF( 13, 3.5 ) : QPointF( 7, 7 );
        REQUIRE( label->pos() == view.viewport()->pos() + view.mapFromScene( anchor ) );
    }
    REQUIRE( caption->toPlainText().toStdString() == "KLIP: 500 modes" );
    REQUIRE( sourceLabels( view ) == std::set<std::string>{ "n/a", "3.25" } );

    QKeyEvent shortcut( QEvent::KeyPress, Qt::Key_O, Qt::NoModifier, "o" );
    QKeyEvent modified( QEvent::KeyPress, Qt::Key_O, Qt::ControlModifier );
    overlay->keyPressEvent( &modified );
    REQUIRE( overlay->overlayEnabled() );

    pointAt( { 4.5, 7 } );
    overlay->keyPressEvent( &shortcut );
    REQUIRE_FALSE( overlay->overlayEnabled() );
    REQUIRE( sourceLabels( view ).empty() );
    REQUIRE( caption->isHidden() );
    REQUIRE( scene.items().size() == 1 );
    QKeyEvent repeat( QEvent::KeyPress, Qt::Key_O, Qt::NoModifier, "o", true );
    overlay->keyPressEvent( &repeat );
    REQUIRE_FALSE( overlay->overlayEnabled() );

    view.m_state.m_cube.m_plane = 0;
    drawFrame( Qt::gray );
    REQUIRE( sourceLabels( view ).empty() );
    pointAt( { 8, 3.5 } );
    overlay->keyPressEvent( &shortcut );
    REQUIRE( overlay->overlayEnabled() );
    REQUIRE_FALSE( caption->isHidden() );
    REQUIRE( caption->toPlainText().toStdString() == "KLIP: 250 modes" );
    checkCircles( { { 10.5, 3.5, 1 } } );
    REQUIRE( sourceLabels( view ) == std::set<std::string>{ "7.50", "-2.00" } );

    view.m_state = {};
    drawFrame( Qt::gray );
    REQUIRE( sourceLabels( view ).empty() );
    REQUIRE( caption->isHidden() );

    view.m_state.m_sources[rtimv::imageState::main].m_fitsPath = klipPath;
    view.m_state.m_cube.m_planeCount = 2;
    drawFrame( Qt::black );
    REQUIRE( sourceLabels( view ).size() == 2 );
    QTimer::singleShot( 0, &application, &QCoreApplication::quit );
    REQUIRE( application.exec() == 0 );
    REQUIRE_FALSE( overlay->overlayEnabled() );
    REQUIRE( sourceLabels( view ).empty() );
    REQUIRE( caption->isHidden() );
    REQUIRE( scene.items().size() == 1 );

    // clang-format off
#ifdef __DOXY_ONLY__
    HCIAnalyzeOverlay productionOverlay;
    productionOverlay.attachOverlay( access, config );
    productionOverlay.updateOverlay();
    productionOverlay.createMarkers();
    productionOverlay.showPlane( 1 );
    productionOverlay.hoveredSource();
    productionOverlay.layoutText();
    productionOverlay.keyPressEvent( &shortcut );
    productionOverlay.enableOverlay();
    productionOverlay.disableOverlay();
    hcireduce::HCISNRMap::open( p4Path );
    hcireduce::HCISNRMap map;
    map.apertureSNR( 1 );
    map.modeCaption( 1 );
#endif
    // clang-format on
}

#include "HCIAnalyzeOverlay_test.moc"
