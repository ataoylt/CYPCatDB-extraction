"""Reposition the six editable wheel labels in the native atlas slide."""
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

from lxml import etree

ROOT = Path(__file__).resolve().parents[1]
PACKAGE = ROOT / "deliverables/PCYPCatDB_BIOSYNTHETIC_REFERENCE_ATLAS_V1_20261206"
SOURCE = PACKAGE / "04_MASTER_ATLAS_V3/MASTER_PATHWAY_ATLAS_V3_B_2x3_EDITABLE.pptx"
OUTPUT = PACKAGE / "植物生物合成途径与CYP步骤图谱_六区环连_可编辑.pptx"
SLIDE = "ppt/slides/slide1.xml"
NS = {
    "a": "http://schemas.openxmlformats.org/drawingml/2006/main",
    "p": "http://schemas.openxmlformats.org/presentationml/2006/main",
}

# Centers in SVG coordinates (3300 × 2356), clockwise from upper left.
LABELS = {
    "3891": ("Artemisinin", 1597, 1092),
    "3892": ("Glycyrrhizin", 1703, 1092),
    "3894": ("Glucobrassicin", 1752, 1176),
    "3896": ("Vindoline", 1703, 1260),
    "3895": ("Berberine", 1597, 1260),
    "3893": ("Sesamin", 1548, 1176),
}

# Filled links overlap the panel rim and the matching wheel sector.
# Colors follow the surrounding panels. There are no arrowheads.
LINKS = [
    ("Artemisinin", "C3E0C4", ((1568, 795), (1569, 916), (1610, 992), (1604, 1057)), 52),
    ("Glycyrrhizin", "F0C4D2", ((1732, 795), (1731, 916), (1690, 992), (1696, 1057)), 52),
    ("Sesamin", "EBDD9E", ((1458, 1171), (1484, 1171), (1493, 1171), (1513, 1171)), 57),
    ("Glucobrassicin", "BDDBEC", ((1842, 1171), (1816, 1171), (1807, 1171), (1787, 1171)), 57),
    ("Berberine", "DACEEC", ((1568, 1547), (1569, 1426), (1610, 1350), (1604, 1285)), 52),
    ("Vindoline", "BFE1D9", ((1732, 1547), (1731, 1426), (1690, 1350), (1696, 1285)), 52),
]


def add_links(xml):
    wheel, = xml.xpath("./p:cSld/p:spTree/p:sp[p:nvSpPr/p:cNvPr/@id='3877']", namespaces=NS)
    for id_, (label, fill, points, width) in enumerate(LINKS, 4100):
        # Build a ribbon from two offset cubic curves.
        vertical = abs(points[-1][1] - points[0][1]) > abs(points[-1][0] - points[0][0])
        dx, dy = (width // 2, 0) if vertical else (0, width // 2)
        first = [(x - dx, y - dy) for x, y in points]
        second = [(x + dx, y + dy) for x, y in reversed(points)]
        left, top = min(x for x, _ in first + second), min(y for _, y in first + second)
        w = max(x for x, _ in first + second) - left
        h = max(y for _, y in first + second) - top

        def point(pair):
            return f'<a:pt x="{pair[0] - left}" y="{pair[1] - top}"/>'

        shape = etree.fromstring(f'''
        <p:sp xmlns:p="{NS["p"]}" xmlns:a="{NS["a"]}">
          <p:nvSpPr><p:cNvPr id="{id_}" name="{label} — ring link"/><p:cNvSpPr/><p:nvPr/></p:nvSpPr>
          <p:spPr>
            <a:xfrm><a:off x="{left * 12700}" y="{top * 12700}"/><a:ext cx="{w * 12700}" cy="{h * 12700}"/></a:xfrm>
            <a:custGeom><a:avLst/><a:gdLst/><a:ahLst/><a:cxnLst/><a:rect l="l" t="t" r="r" b="b"/>
              <a:pathLst><a:path w="{w}" h="{h}">
                <a:moveTo>{point(first[0])}</a:moveTo>
                <a:cubicBezTo>{"".join(map(point, first[1:]))}</a:cubicBezTo>
                <a:lnTo>{point(second[0])}</a:lnTo>
                <a:cubicBezTo>{"".join(map(point, second[1:]))}</a:cubicBezTo><a:close/>
              </a:path></a:pathLst>
            </a:custGeom>
            <a:solidFill><a:srgbClr val="{fill}"/></a:solidFill>
            <a:ln w="19050"><a:solidFill><a:srgbClr val="789487"/></a:solidFill></a:ln>
          </p:spPr>
        </p:sp>''')
        wheel.addprevious(shape)


def main():
    with ZipFile(SOURCE) as source:
        xml = etree.fromstring(source.read(SLIDE))
        add_links(xml)
        for shape_id, (label, x, y) in LABELS.items():
            shape, = xml.xpath(
                f"./p:cSld/p:spTree/p:sp[p:nvSpPr/p:cNvPr/@id='{shape_id}']",
                namespaces=NS,
            )
            transform = shape.find("p:spPr/a:xfrm", NS)
            transform.attrib.pop("rot", None)
            offset = transform.find("a:off", NS)
            extent = transform.find("a:ext", NS)
            width, height = 1117600, 215900
            offset.set("x", str(round(x * 12700 - width / 2)))
            offset.set("y", str(round(y * 12700 - height / 2)))
            extent.set("cx", str(width))
            extent.set("cy", str(height))
            text_run, = shape.xpath(".//a:r/a:t", namespaces=NS)
            text_run.text = label
            for props in shape.xpath(".//a:rPr", namespaces=NS):
                props.set("sz", "800")
        assert not xml.xpath(".//p:pic", namespaces=NS)
        with ZipFile(OUTPUT, "w", ZIP_DEFLATED) as output:
            for entry in source.infolist():
                body = etree.tostring(xml) if entry.filename == SLIDE else source.read(entry)
                output.writestr(entry, body)


if __name__ == "__main__":
    main()
