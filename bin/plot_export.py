"""Light figure exports rendered separately from the live plots."""
from pathlib import Path

from PySide6 import QtCore, QtGui
import pyqtgraph as pg
from pyqtgraph.exporters import ImageExporter

from statistics_svg import export_svg


NAVY = '#142b5c'


def scaled_font(original, factor):
    font = QtGui.QFont(original)
    if font.pixelSize() > 0:
        font.setPixelSize(round(font.pixelSize() * factor))
    else:
        font.setPointSizeF(font.pointSizeF() * factor)
    return font


def light_plot(source, *, spectrum_fonts=False):
    plot = pg.PlotWidget(background='w')
    plot.invertX(source.getViewBox().xInverted())
    plot.invertY(source.getViewBox().yInverted())
    plot.hideButtons()
    plot.getViewBox().setBorder('k')
    for name in ('left', 'bottom'):
        original = source.getAxis(name)
        axis = plot.getAxis(name)
        axis.setPen('k')
        axis.setTickPen('k')
        axis.setTextPen('k')
        if spectrum_fonts:
            axis.label.setFont(scaled_font(axis.label.font(), 2))
            axis.setTickFont(scaled_font(axis.font(), 1.5))
            axis.setStyle(tickTextWidth=45, tickTextHeight=27)
        axis.setLabel(original.labelText, units=original.labelUnits, color='#000000')
        axis.setStyle(showValues=original.style['showValues'])
        axis.setLogMode(original.logMode)
        axis.enableAutoSIPrefix(original.autoSIPrefix)
        axis.setGrid(original.grid)
    left = source.getAxis('left')
    width = left.width()
    if spectrum_fonts:
        label_width = plot.getAxis('left').label.boundingRect().height() * .8 if left.label.isVisible() else 0
        width = max(width, 1.5 * left.textWidth + label_width + left.style['tickTextOffset'][0])
    plot.getAxis('left').setWidth(width)
    if spectrum_fonts:
        bottom = source.getAxis('bottom')
        height = 1.5 * bottom.textHeight + bottom.style['tickTextOffset'][1] if bottom.style['showValues'] else 0
        if bottom.label.isVisible():
            height += plot.getAxis('bottom').label.boundingRect().height() * .8
        plot.getAxis('bottom').setHeight(max(bottom.height(), height))
    title = source.plotItem.titleLabel
    if title.isVisible():
        plot.setTitle(title.text, color='#000000')
        label = plot.plotItem.titleLabel
        height = max(30, label.item.boundingRect().height())
        label.setMaximumHeight(height)
        plot.plotItem.layout.setRowFixedHeight(0, height)
    return plot


def _colored_pen(pen, color):
    result = QtGui.QPen(pg.mkPen(pen))
    result.setColor(QtGui.QColor(color))
    return result


def _light_item(item, color=NAVY, *, roi_region=False, signal_label=False):
    if isinstance(item, pg.PlotDataItem):
        x, y = item.getData()
        if x is None or len(x) == 0:
            return None
        return pg.PlotDataItem(x, y, pen=_colored_pen(item.opts['pen'], color),
                               symbol=item.opts['symbol'], symbolSize=item.opts['symbolSize'],
                               symbolPen=None, symbolBrush=color, name=item.name())
    if isinstance(item, pg.ScatterPlotItem):
        spots = [
            dict(pos=point.pos(), size=point.size(), symbol=point.symbol(), pen=pg.mkPen(NAVY),
                 brush=pg.mkBrush(None if point.brush().style() == QtCore.Qt.BrushStyle.NoBrush else NAVY))
            for point in item.points()
        ]
        return pg.ScatterPlotItem(spots=spots, useCache=False)
    if isinstance(item, pg.ErrorBarItem):
        return pg.ErrorBarItem(**{**item.opts, 'pen': pg.mkPen('k')})
    if isinstance(item, pg.LinearRegionItem):
        alpha = item.brush.color().alpha()
        return pg.LinearRegionItem(item.getRegion(), orientation=item.orientation, movable=False,
                                   pen=item.lines[0].pen if roi_region else _colored_pen(item.lines[0].pen, '#000000'),
                                   brush=item.brush if roi_region else pg.mkBrush(0, 0, 0, alpha))
    if isinstance(item, pg.InfiniteLine):
        return pg.InfiniteLine(item.value(), angle=item.angle, pen=_colored_pen(item.pen, '#000000'))
    if isinstance(item, pg.ImageItem) and item.image is not None:
        image = pg.ImageItem(item.image, axisOrder=item.axisOrder, lut=item.lut,
                             levels=item.getLevels(), autoLevels=False)
        image.setTransform(item.transform())
        image.setPos(item.pos())
        return image
    if isinstance(item, pg.TextItem):
        label = pg.TextItem(item.toPlainText(), color=item.color if signal_label else 'k',
                            anchor=(1, .5) if signal_label else item.anchor,
                            angle=90 if signal_label else 0)
        if signal_label:
            label.setFont(scaled_font(label.textItem.font(), 1.5))
        label.setPos(item.pos())
        return label
    return None


def save_light_plot(source, path, *, bottom_ticks=None, left_ticks=None, legend=False, dpi=None, series_colors=None,
                    spectrum_fonts=False, integral_labels=(), signal_labels=(), roi_regions=()):
    path = Path(path)
    plot = light_plot(source, spectrum_fonts=spectrum_fonts)
    plot.setAttribute(QtCore.Qt.WidgetAttribute.WA_DontShowOnScreen)
    try:
        if legend:
            plot.addLegend(labelTextColor='k', brush='w')
        if bottom_ticks is not None:
            plot.getAxis('bottom').setTicks([bottom_ticks])
        if left_ticks is not None:
            plot.getAxis('left').setTicks([left_ticks])
        for item in source.plotItem.items:
            if not item.isVisible() or item in integral_labels:
                continue
            color = series_colors.get(item.name(), NAVY) if series_colors and isinstance(item, pg.PlotDataItem) else NAVY
            copy = _light_item(item, color, roi_region=item in roi_regions, signal_label=item in signal_labels)
            if copy is not None:
                copy.setZValue(item.zValue())
                if legend and isinstance(item, pg.InfiniteLine) and getattr(item, 'label', None) is not None:
                    pg.InfLineLabel(copy, text=item.label.format, position=item.label.orthoPos, color='k')
                plot.addItem(copy)
        plot.resize(max(source.width(), 600), max(source.height(), 300))
        plot.show()
        x_range, y_range = source.getViewBox().viewRange()
        plot.setRange(xRange=x_range, yRange=y_range, padding=0)
        if path.suffix.lower() == '.svg':
            export_svg(plot.plotItem, path)
        elif path.suffix.lower() == '.png':
            exporter = ImageExporter(plot.plotItem)
            exporter.parameters()['width'] = 1600
            if dpi is None:
                exporter.export(str(path))
            else:
                image = exporter.export(toBytes=True)
                image.setDotsPerMeterX(round(dpi / .0254))
                image.setDotsPerMeterY(round(dpi / .0254))
                if not image.save(str(path), 'PNG'):
                    raise OSError(f'Could not save PNG: {path}')
        else:
            raise ValueError('Wybierz rozszerzenie PNG lub SVG.')
    finally:
        plot.close()
        plot.deleteLater()
