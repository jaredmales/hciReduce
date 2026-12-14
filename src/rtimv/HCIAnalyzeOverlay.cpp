/** \file HCIAnalyzeOverlay.cpp
 * \brief Displays hciAnalyze exclusion masks, aperture SNRs, and reduction modes in rtimv.
 */

#include "HCIAnalyzeOverlay.hpp"

#include <algorithm>
#include <cmath>
#include <format>

#include <QCoreApplication>
#include <QEvent>
#include <QFont>
#include <QFontMetrics>
#include <QGraphicsEllipseItem>
#include <QPen>
#include <QTextDocument>

namespace
{

/// Format the resolved source geometry and current aperture measurement for the expanded label.
QString sourceDetails( const hcireduce::HCISNRSource &source, /**< [in] source metadata in FITS coordinates */
                       const QString &value /**< [in] formatted SNR of the displayed plane */ )
{
    QString name = QString::fromStdString( source.m_name ).replace( '_', ' ' );
    if( !name.isEmpty() )
    {
        name[0] = name.at( 0 ).toUpper();
    }
    const auto pa = source.m_positionAngle ? std::format( "{:.1f}°", *source.m_positionAngle ) : "n/a";
    const auto sep = source.m_separation ? std::format( "{:.1f} px", *source.m_separation ) : "n/a";
    return name + QString::fromStdString( std::format( "\nPA  {}\nSep  {}\nSNR  ", pa, sep ) ) + value;
}

} // namespace

HCIAnalyzeOverlay::~HCIAnalyzeOverlay()
{
    clearMarkers();
    delete m_modeLabel.data();
}

int HCIAnalyzeOverlay::attachOverlay( rtimvOverlayAccess &access, mx::app::appConfigurator & )
{
    m_view = access.m_graphicsView;
    if( !m_view || !m_view->scene() )
    {
        return -1;
    }

    m_host = access.m_mainWindowObject;
    if( m_host )
    {
        const int method = m_host->metaObject()->indexOfMethod( "mtxTry_fontLuminance(QTextEdit*,bool)" );
        if( method >= 0 )
        {
            m_fontLuminance = m_host->metaObject()->method( method );
        }
    }
    m_modeLabel = createText( "hciAnalyzeModeCaption" );
    m_modeLabel->move( 8, 8 );
    m_view->viewport()->installEventFilter( this );
    connect( m_view,
             &rtimvGraphicsView::mouseCoordsChanged,
             this,
             [this]()
             {
                 m_mousePosition = QPoint( m_view->mouseViewX(), m_view->mouseViewY() );
                 if( m_plane )
                 {
                     layoutText( true );
                 }
             } );

    // rtimv keeps the plugin loaded past QApplication teardown.
    connect( QCoreApplication::instance(), &QCoreApplication::aboutToQuit, this, &HCIAnalyzeOverlay::disableOverlay );

    // Local FITS frames redraw the scene without dispatching rtimv's FPS or age overlay updates.
    connect( m_view->scene(), &QGraphicsScene::changed, this, [this]() { updateOverlay(); } );
    pluginLogVerbose( "enabling hciAnalyze SNR overlay" );
    return updateOverlay();
}

void HCIAnalyzeOverlay::clearMarkers()
{
    for( auto &label : m_sourceLabels )
    {
        delete label.m_text.data();
    }
    m_sourceLabels.clear();
    delete m_markers.data();
    m_plane.reset();
    m_hovered.reset();
    m_textTransform.reset();
    if( m_modeLabel )
    {
        m_modeLabel->hide();
    }
}

QTextEdit *HCIAnalyzeOverlay::createText( const QString &name )
{
    // Keep the text outside the scrolling viewport and use scene coordinates for its placement.
    auto *label = new QTextEdit( m_view );
    label->setObjectName( name );
    m_view->textEditSetup( label );
    label->setLineWrapMode( QTextEdit::NoWrap );
    constexpr double fontScale = 1.75;
    QFont font = m_view->font();
    if( font.pixelSize() > 0 )
    {
        font.setPixelSize( qRound( fontScale * font.pixelSize() ) );
    }
    else
    {
        font.setPointSizeF( fontScale * font.pointSizeF() );
    }
    label->setFont( font );
    label->document()->setDefaultFont( font );
    label->document()->setDocumentMargin( 2 );
    label->hide();
    return label;
}

void HCIAnalyzeOverlay::setText( QTextEdit &label, const QString &value, const QColor &color )
{
    if( label.toPlainText() != value )
    {
        label.setPlainText( value );
        label.selectAll();
        label.setTextColor( color );
        label.setTextBackgroundColor( Qt::transparent );
        label.moveCursor( QTextCursor::Start );
        const QFontMetrics metrics( label.font() );
        const int padding = static_cast<int>( std::ceil( 2 * label.document()->documentMargin() ) ) + 2;
        label.resize( metrics.size( 0, value ) + QSize( padding, padding ) );
    }
    label.setVisible( !value.isEmpty() );
}

void HCIAnalyzeOverlay::applyFontLuminance( QTextEdit &label )
{
    if( !m_host || !m_fontLuminance.isValid() || !label.isVisible() )
    {
        return;
    }

    // The native hook changes the current character format, so select the existing text first.
    const auto cursor = label.textCursor();
    label.selectAll();
    m_fontLuminance.invoke( m_host, Qt::DirectConnection, Q_ARG( QTextEdit *, &label ), Q_ARG( bool, false ) );
    label.setTextCursor( cursor );
}

std::optional<std::size_t> HCIAnalyzeOverlay::hoveredSource() const
{
    if( !m_view->viewport()->rect().contains( m_mousePosition ) )
    {
        return std::nullopt;
    }
    const QPointF position = m_view->mapToScene( m_mousePosition );
    std::optional<std::size_t> nearest;
    double best = 0;
    for( std::size_t index = 0; index < m_sourceLabels.size(); ++index )
    {
        const auto &label = m_sourceLabels[index];
        const auto delta = position - label.m_center;
        const double distanceSquared = QPointF::dotProduct( delta, delta );
        if( distanceSquared <= label.m_radius * label.m_radius && ( !nearest || distanceSquared < best ) )
        {
            nearest = index;
            best = distanceSquared;
        }
    }
    return nearest;
}

void HCIAnalyzeOverlay::layoutText( bool mouseOnly )
{
    if( !m_view->isVisible() )
    {
        return;
    }
    const auto hovered = hoveredSource();
    if( mouseOnly && hovered == m_hovered )
    {
        return;
    }
    m_hovered = hovered;
    m_textTransform = m_view->viewportTransform();
    const QRect viewport = m_view->viewport()->geometry();
    for( std::size_t index = 0; index < m_sourceLabels.size(); ++index )
    {
        const auto &label = m_sourceLabels[index];
        const QPointF offset( label.m_radius + 1, 0 );
        QPoint anchor = viewport.topLeft() + m_view->mapFromScene( label.m_center + offset );
        if( index == m_hovered )
        {
            setText( *label.m_text, sourceDetails( m_map->sources()[index], label.m_value ), label.m_color );
            label.m_text->raise();
            const int width = label.m_text->width();
            const int height = label.m_text->height();
            if( anchor.x() + width > viewport.x() + viewport.width() )
            {
                anchor.setX( viewport.x() + m_view->mapFromScene( label.m_center - offset ).x() - width );
            }
            anchor.setX(
                std::clamp( anchor.x(), viewport.x(), viewport.x() + std::max( 0, viewport.width() - width ) ) );
            anchor.setY(
                std::clamp( anchor.y(), viewport.y(), viewport.y() + std::max( 0, viewport.height() - height ) ) );
        }
        else
        {
            setText( *label.m_text, label.m_value, label.m_color );
        }
        label.m_text->move( anchor );
        applyFontLuminance( *label.m_text );
    }
    applyFontLuminance( *m_modeLabel );
}

bool HCIAnalyzeOverlay::eventFilter( QObject *watched, QEvent *event )
{
    if( m_view && m_modeLabel && m_plane && watched == m_view->viewport() && event->type() == QEvent::Paint &&
        m_view->viewportTransform() != m_textTransform )
    {
        layoutText();
    }
    return rtimvOverlayInterface::eventFilter( watched, event );
}

void HCIAnalyzeOverlay::createMarkers()
{
    m_markers = new QGraphicsWidget;
    m_markers->setZValue( 20 );
    m_markers->setAcceptedMouseButtons( Qt::NoButton );
    m_view->scene()->addItem( m_markers );
    const double apertureRadius = m_map->apertureRadius();
    const QColor statusColor( m_view->statusTextFontColor() );
    m_sourceLabels.reserve( m_map->sources().size() );

    for( const auto &source : m_map->sources() )
    {
        // rtimv flips FITS Y when drawing the image. Scene coordinates refer to pixel edges.
        const double x = source.m_x + 0.5;
        const double y = m_map->height() - source.m_y - 0.5;
        const auto addCircle = [this, x, y]( double radius, const QPen &pen )
        {
            auto *circle = new QGraphicsEllipseItem( x - radius, y - radius, 2 * radius, 2 * radius, m_markers );
            circle->setPen( pen );
            circle->setAcceptedMouseButtons( Qt::NoButton );
        };

        const QColor color = source.m_isFake ? QColor( Qt::yellow ) : statusColor;
        QPen aperturePen( color, 3 );
        aperturePen.setCosmetic( true );
        addCircle( apertureRadius, aperturePen );
        const double exclusionRadius = source.m_exclusionRadius.value_or( apertureRadius );
        if( exclusionRadius != apertureRadius )
        {
            QPen exclusionPen( color, 2, Qt::DashLine );
            exclusionPen.setCosmetic( true );
            addCircle( exclusionRadius, exclusionPen );
        }

        m_sourceLabels.push_back( { QPointF( x, y ),
                                    std::max( apertureRadius, exclusionRadius ),
                                    createText( "hciAnalyzeSourceLabel" ),
                                    color,
                                    {} } );
    }
}

void HCIAnalyzeOverlay::showPlane( std::uint32_t plane )
{
    const auto snr = m_map->apertureSNR( plane );
    for( std::size_t index = 0; index < snr.size(); ++index )
    {
        const auto value = std::isfinite( snr[index] ) ? std::format( "{:.2f}", snr[index] ) : "n/a";
        m_sourceLabels[index].m_value = QString::fromStdString( value );
    }
    const auto caption = m_map->modeCaption( plane );
    setText( *m_modeLabel, QString::fromStdString( caption ), QColor( m_view->statusTextFontColor() ) );
    m_plane = plane;
}

int HCIAnalyzeOverlay::updateOverlay()
{
    if( !m_enabled || !m_view || !m_view->scene() || !m_modeLabel )
    {
        return 0;
    }

    const auto state = imageState();
    const auto &path = state.m_sources[rtimv::imageState::main].m_fitsPath;
    std::error_code error;
    const auto fileTime =
        path.empty() ? std::filesystem::file_time_type{} : std::filesystem::last_write_time( path, error );
    if( path.empty() || error || state.m_cube.m_planeCount == 0 )
    {
        clearMarkers();
        m_path.clear();
        m_map.reset();
        return 0;
    }

    if( path != m_path || fileTime != m_fileTime )
    {
        clearMarkers();
        m_map = hcireduce::HCISNRMap::open( path );
        m_path = path;
        m_fileTime = fileTime;
    }
    if( !m_map )
    {
        return 0;
    }

    // In a FITS directory the viewer's plane index identifies the file, which can itself be 2D.
    const std::uint32_t plane = m_map->planeCount() == 1 ? 0 : state.m_cube.m_plane;
    if( plane >= static_cast<std::uint64_t>( m_map->planeCount() ) )
    {
        clearMarkers();
        return 0;
    }
    if( !m_markers )
    {
        createMarkers();
    }
    if( m_plane != plane )
    {
        showPlane( plane );
    }
    layoutText();
    return 0;
}

void HCIAnalyzeOverlay::keyPressEvent( QKeyEvent *event )
{
    if( event->key() != Qt::Key_O || event->modifiers() != Qt::NoModifier || event->isAutoRepeat() )
    {
        return;
    }

    if( overlayEnabled() )
    {
        disableOverlay();
    }
    else
    {
        enableOverlay();
    }
}

bool HCIAnalyzeOverlay::overlayEnabled()
{
    return m_enabled;
}

void HCIAnalyzeOverlay::enableOverlay()
{
    m_enabled = true;
    updateOverlay();
}

void HCIAnalyzeOverlay::disableOverlay()
{
    m_enabled = false;
    clearMarkers();
}

std::vector<std::string> HCIAnalyzeOverlay::info()
{
    return { "hciAnalyze SNR overlay (o toggles visibility)",
             "           SNR aperture (solid), noise exclusion (dashed), injected fakes (yellow)",
             "           Hover inside a circle for source details." };
}
