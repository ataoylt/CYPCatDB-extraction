"""Lay out the six editable atlas panels around a shared circular hub."""
from copy import deepcopy
from math import cos, radians, sin
from zipfile import ZIP_DEFLATED, ZipFile

from lxml import etree as ET

from refine_native_pathway_atlas_pptx import NS, PACKAGE, SLIDE, SOURCE

OUTPUT = PACKAGE / "植物生物合成途径与CYP步骤图谱_参考图构图_可编辑.pptx"
CX, CY, R = 1650, 1171, 390
SECTORS = [
    (3892, "Glycyrrhizin", -90, "F4D6DD"),
    (3894, "Glucobrassicin", -30, "D7EAF2"),
    (3896, "MIA / Vindoline", 30, "E0F1EC"),
    (3895, "Natural berberine", 90, "E7DDF2"),
    (3893, "Sesamin", 150, "F5EDCD"),
    (3891, "Artemisinin", 210, "DAECD9"),
]


def fragment(body):
    return ET.fromstring(
        f'<root xmlns:p="{NS["p"]}" xmlns:a="{NS["a"]}">{body}</root>'
    )[0]


def native_group(shapes, shape_id, name, anchor_x):
    """Reserve a curved central margin while retaining editable molecules."""
    scale = 0.79
    group = fragment(f'''
    <p:grpSp>
      <p:nvGrpSpPr><p:cNvPr id="{shape_id}" name="{name}"/><p:cNvGrpSpPr/><p:nvPr/></p:nvGrpSpPr>
      <p:grpSpPr><a:xfrm>
        <a:off x="{round(anchor_x * (1-scale)*12700)}" y="{round(CY * (1-scale)*12700)}"/>
        <a:ext cx="{round(41910000*scale)}" cy="{round(29921200*scale)}"/>
        <a:chOff x="0" y="0"/><a:chExt cx="41910000" cy="29921200"/>
      </a:xfrm></p:grpSpPr>
    </p:grpSp>''')
    shapes[0].addprevious(group)
    group.extend(shapes)


def sector(shape_id, title, angle, fill):
    # One editable freeform per sector, sampled at two-degree intervals.
    points = [(CX + R * cos(radians(a)), CY + R * sin(radians(a)))
              for a in range(angle, angle + 61, 2)]
    size = 2 * R
    outline = "".join(f'<a:lnTo><a:pt x="{round(x-CX+R)}" y="{round(y-CY+R)}"/></a:lnTo>'
                      for x, y in points)
    return fragment(f'''
    <p:sp><p:nvSpPr><p:cNvPr id="{shape_id}" name="{title} sector"/><p:cNvSpPr/><p:nvPr/></p:nvSpPr>
      <p:spPr><a:xfrm><a:off x="{(CX-R)*12700}" y="{(CY-R)*12700}"/><a:ext cx="{size*12700}" cy="{size*12700}"/></a:xfrm>
        <a:custGeom><a:avLst/><a:gdLst/><a:ahLst/><a:cxnLst/><a:rect l="l" t="t" r="r" b="b"/>
          <a:pathLst><a:path w="{size}" h="{size}"><a:moveTo><a:pt x="{R}" y="{R}"/></a:moveTo>{outline}<a:close/></a:path></a:pathLst>
        </a:custGeom><a:solidFill><a:srgbClr val="{fill}"/></a:solidFill>
        <a:ln w="76200"><a:solidFill><a:srgbClr val="FFFFFF"/></a:solidFill></a:ln>
      </p:spPr>
    </p:sp>''')


def reposition(shape, x, y, w, h):
    tf = shape.find("p:spPr/a:xfrm", NS)
    tf.attrib.pop("rot", None)
    tf.find("a:off", NS).attrib.update({"x": str(round((x-w/2)*12700)), "y": str(round((y-h/2)*12700))})
    tf.find("a:ext", NS).attrib.update({"cx": str(round(w*12700)), "cy": str(round(h*12700))})


def text_box(shape, label, x, y, w, size, color):
    reposition(shape, x, y, w, size * 1.5)
    shape.find(".//a:t", NS).text = label
    body = shape.find("p:txBody/a:bodyPr", NS)
    body.attrib.update({"lIns": "0", "rIns": "0", "tIns": "0", "bIns": "0", "anchor": "ctr", "wrap": "none"})
    for props in shape.xpath(".//a:pPr", namespaces=NS):
        props.set("algn", "ctr")
    for run in shape.xpath(".//a:rPr", namespaces=NS):
        run.set("sz", str(size*100))
        run.set("b", "1")
        run.set("i", "0")
        run.find("a:solidFill/a:srgbClr", NS).set("val", color)
        run.find("a:latin", NS).set("typeface", "Cambria")


def main():
    with ZipFile(SOURCE) as original:
        xml = ET.fromstring(original.read(SLIDE))
        tree = xml.find("p:cSld/p:spTree", NS)
        entries = {}
        for child in tree:
            item = child.xpath("./* /p:cNvPr", namespaces=NS)
            if item:
                entries[int(item[0].get("id"))] = (child, item[0].get("name"))

        def middle(start, end, prefix, x, id_, name):
            shapes = [shape for i, (shape, label) in entries.items()
                      if start <= i <= end or label.startswith(prefix)]
            if id_ == 4201:
                # The source grouped several shared node IDs across two panels.
                # Split the right-panel geometry out before moving it.
                for j, node_id in enumerate((3934, 3935, 3936, 3937, 3938, 3940)):
                    parent = entries[node_id][0]
                    molecule = deepcopy(parent)
                    pr = molecule.find("p:nvGrpSpPr/p:cNvPr", NS)
                    pr.attrib.update({"id": str(4250+j), "name": f"Glucobrassicin structure {j+1}"})
                    for child in list(molecule)[2:]:
                        child_id = int(child.find("p:nvSpPr/p:cNvPr", NS).get("id"))
                        if not start <= child_id <= end:
                            molecule.remove(child)
                    keep = {s.find("p:nvSpPr/p:cNvPr", NS).get("id") for s in list(molecule)[2:]}
                    for child in list(parent)[2:]:
                        if child.find("p:nvSpPr/p:cNvPr", NS).get("id") in keep:
                            parent.remove(child)
                    shapes.append(molecule)
            native_group(shapes, id_, name, x)

        middle(1713, 2025, "structure S", 34, 4200, "Sesamin panel content")
        middle(2027, 2460, "structure gluc-", 3266, 4201, "Glucobrassicin panel content")
        for i in (1715, 2029, 1719, 2033):
            body = entries[i][0].find("p:txBody/a:bodyPr", NS)
            if body is not None:
                body.set("wrap", "none")
        for i, top_delta, height_delta in ((14,0,58), (916,0,58),
                (1712,58,-116), (2026,58,-116), (2461,-58,58), (3192,-58,58)):
            tf = entries[i][0].find("p:spPr/a:xfrm", NS)
            off, ext = tf.find("a:off", NS), tf.find("a:ext", NS)
            off.set("y", str(int(off.get("y")) + top_delta * 12700))
            ext.set("cy", str(int(ext.get("cy")) + height_delta * 12700))
        for i in range(3193, 3198):
            shape = entries[i][0]
            off = shape.find("p:spPr/a:xfrm/a:off", NS)
            off.set("x", str(int(off.get("x")) + 240 * 12700))

        wheel = entries[3877][0]
        for j, (i, label, angle, color) in enumerate(SECTORS):
            wheel.addprevious(sector(4210+j, label, angle, color))
        core = deepcopy(entries[3897][0])
        core.find("p:nvSpPr/p:cNvPr", NS).attrib.update({"id": "4230", "name": "Center disc"})
        reposition(core, CX, CY, 370, 370)
        style = core.find("p:spPr", NS)
        style.find("a:solidFill/a:srgbClr", NS).set("val", "FFFFFF")
        line = style.find("a:ln", NS)
        if line is not None:
            for item in list(line):
                line.remove(item)
            ET.SubElement(line, f'{{{NS["a"]}}}noFill')
        wheel.addprevious(core)
        for i, label, angle, _ in SECTORS:
            shape = entries[i][0]
            r = radians(angle + 30)
            text_box(shape, label, CX + 285*cos(r), CY + 285*sin(r), 240, 23, "143C32")
            wheel.addprevious(shape)
        for i, word in enumerate(("Representative", "plant biosynthetic", "pathways and", "PCYPCatDB", "CYP steps")):
            shape = deepcopy(entries[3902][0])
            shape.find("p:nvSpPr/p:cNvPr", NS).attrib.update({"id": str(4240+i), "name": word})
            text_box(shape, word, CX, CY - 87 + i*44, 350, 33, "143C32")
            wheel.addprevious(shape)
        for i in range(3877, 3905):
            if i not in {row[0] for row in SECTORS}:
                tree.remove(entries[i][0])

        assert not xml.xpath(".//p:pic", namespaces=NS)
        with ZipFile(OUTPUT, "w", ZIP_DEFLATED) as output:
            for entry in original.infolist():
                output.writestr(entry, ET.tostring(xml) if entry.filename == SLIDE else original.read(entry))


if __name__ == "__main__":
    main()
