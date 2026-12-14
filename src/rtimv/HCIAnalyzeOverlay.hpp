/** \file HCIAnalyzeOverlay.hpp
 * \brief Declares the rtimv plugin for annotating hciAnalyze SNR maps.
 */

#ifndef HCIAnalyzeOverlay_hpp
#define HCIAnalyzeOverlay_hpp

#include <filesystem>

#include <QColor>
#include <QGraphicsWidget>
#include <QMetaMethod>
#include <QPointer>
#include <QTextEdit>
#include <QTransform>

#include <rtimv/rtimvInterfaces.hpp>

#include "HCISNRMap.hpp"

/// Annotate the currently displayed plane of a local hciAnalyze FITS map.
class HCIAnalyzeOverlay : public rtimvOverlayInterface
{
    Q_OBJECT
    Q_PLUGIN_METADATA( IID rtimvOverlayInterface_iid )
    Q_INTERFACES( rtimvOverlayInterface )

  private:
    /// Screen-sized source label positioned beside the outermost circle in the image scene.
    struct SourceLabel
    {
        QPointF m_center;           ///< Scene coordinates shared by both circles.
        double m_radius;            ///< Outer radius for label placement and pointer hit testing.
        QPointer<QTextEdit> m_text; ///< Text widget owned by the view.
        QColor m_color;             ///< Foreground color shared with this source's circles.
        QString m_value;            ///< Formatted aperture maximum for the displayed plane.
    };

    QPointer<rtimvGraphicsView> m_view;         ///< Viewer that owns the viewport and displays the scene.
    QPointer<QObject> m_host;                   ///< Main window exposing the native font luminance method.
    QMetaMethod m_fontLuminance;                ///< Optional invokable for adapting the text background.
    QPointer<QGraphicsWidget> m_markers;        ///< Scene owner of the source circles.
    QPointer<QTextEdit> m_modeLabel;            ///< Fixed-position caption owned by the view.
    std::vector<SourceLabel> m_sourceLabels;    ///< View-owned text and scene positions in FITS source order.
    std::optional<QTransform> m_textTransform;  ///< Transform used to position visible labels on the last refresh.
    QPoint m_mousePosition{ -1, -1 };           ///< Last viewport position reported by rtimv, negative on exit.
    std::optional<std::size_t> m_hovered;       ///< Index of the source currently showing details.

    std::optional<hcireduce::HCISNRMap> m_map;  ///< Open FITS file and source metadata for the current image.
    std::string m_path;                         ///< Last path examined, including files without hciAnalyze metadata.
    std::filesystem::file_time_type m_fileTime; ///< Modification time at the last open.
    std::optional<std::uint32_t> m_plane;       ///< Plane represented by the currently drawn labels.
    bool m_enabled{ true };                     ///< True when the viewer permits the overlay to display.

    /// Remove the previous source markers and hide the mode caption.
    void clearMarkers();

    /// Create a screen-sized text widget using the viewer's overlay styling.
    QTextEdit *createText( const QString &name /**< [in] widget name */ );

    /// Set the text and fit the widget to all lines.
    void setText( QTextEdit &label,     /**< [in,out] overlay text widget */
                  const QString &value, /**< [in] text to display */
                  const QColor &color /**< [in] foreground color */ );

    /// Adapt the background of the existing text to the displayed pixels underneath.
    void applyFontLuminance( QTextEdit &label /**< [in,out] positioned overlay text widget */ );

    /// Find the nearest source whose aperture or exclusion circle contains the pointer.
    std::optional<std::size_t> hoveredSource() const;

    /// Place the source labels and expand the one under the pointer.
    void layoutText( bool mouseOnly = false /**< [in] skip unchanged hover targets on mouse movement */ );

    /// Create unscaled labels and scene-scaled circles for the SNR aperture and any distinct exclusion mask.
    void createMarkers();

    /// Set aperture SNRs and the mode caption for the selected plane.
    void showPlane( std::uint32_t plane /**< [in] zero-based plane in the open FITS file */ );

  protected:
    /// Follow zoom and pan when the scene itself has no pending changes.
    bool eventFilter( QObject *watched, /**< [in] object receiving the event */
                      QEvent *event /**< [in] event dispatched by Qt */ ) override;

  public:
    /// Remove the plugin's items at unload.
    ~HCIAnalyzeOverlay() override;

    /// Attach to the viewer and prepare its upper-left caption.
    int attachOverlay( rtimvOverlayAccess &access, /**< [in] viewer scene and viewport access */
                       mx::app::appConfigurator &config /**< [in] viewer configuration */ ) override;

    /// Read the current image state and refresh its annotations when it changes.
    int updateOverlay() override;

    /// Toggle the overlay on an unmodified press of the o key.
    void keyPressEvent( QKeyEvent *event /**< [in] key event forwarded by rtimv */ ) override;

    /// Report whether the overlay is enabled.
    bool overlayEnabled() override;

    /// Enable the overlay and display any available annotations.
    void enableOverlay() override;

    /// Hide the overlay until the viewer enables it.
    void disableOverlay() override;

    /// Describe the plugin in the viewer's plugin list.
    std::vector<std::string> info() override;
};

#endif // HCIAnalyzeOverlay_hpp
