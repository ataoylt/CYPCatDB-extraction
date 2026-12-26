#!/usr/bin/env python3
"""Figure 1: Event vs Evidence; explicit ESP; unresolved with no pathway completion."""

from pathlib import Path
from PIL import Image, ImageDraw, ImageFont

OUT = Path("/Users/yangliantao/Desktop/程序设计报告/figures/fig1_catalytic_event_model.png")


def font(size, bold=False):
    for p, i in (
        ("/System/Library/Fonts/PingFang.ttc", 2 if bold else 0),
        ("/System/Library/Fonts/STHeiti Medium.ttc" if bold else "/System/Library/Fonts/STHeiti Light.ttc", 0),
        ("/System/Library/Fonts/Supplemental/Arial Unicode.ttf", 0),
    ):
        try:
            return ImageFont.truetype(p, size, index=i)
        except OSError:
            continue
    return ImageFont.load_default()


def box(d, xy, fill, outline, r=14, w=2):
    d.rounded_rectangle(xy, radius=r, fill=fill, outline=outline, width=w)


def main():
    W, H = 2400, 1320
    img = Image.new("RGB", (W, H), "white")
    d = ImageDraw.Draw(img)
    ink, muted = (15, 23, 42), (100, 116, 139)
    green, red, sea, gold = (15, 107, 71), (159, 18, 57), (30, 90, 138), (146, 64, 14)
    fT, fH, fB, fS = font(28, True), font(20, True), font(17), font(14)

    d.text((40, 20), "Figure 1.  知识单位是 CatalyticEvent；EvidenceClaim 只提供出处。禁止通路补全。", font=fT, fill=ink)

    # three columns
    cols = [(36, 80, 780), (812, 80, 1556), (1588, 80, 2364)]
    titles = [
        "A  两个对象，不是一行 CSV",
        "B  明确的一步 E–S–P",
        "C  未解析产物：保持 unresolved",
    ]
    for (x0, y0, x1), t in zip(cols, titles):
        box(d, (x0, y0, x1, 1260), (248, 250, 252), (226, 232, 240), 18)
        d.text((x0 + 24, y0 + 18), t, font=fH, fill=sea)

    # A: event + two claims
    x0 = 36
    box(d, (70, 160, 746, 430), (240, 253, 246), green, 16)
    d.text((94, 180), "CatalyticEvent", font=fH, fill=green)
    d.text((94, 220), "event_id   ·   E, S, P, T, O, Q", font=fB, fill=ink)
    d.text((94, 260), "一个 PMID 里的一段话  ≠  一个独立反应。", font=fS, fill=muted)
    d.text((94, 300), "同一 E–S–P 可被多篇文献、多次实验支持。", font=fS, fill=ink)
    d.text((94, 350), "数量分层见图2，本栏只标明对象。", font=fS, fill=muted)

    box(d, (90, 470, 360, 700), "white", sea, 12)
    d.text((110, 490), "EvidenceClaim 1", font=fH, fill=sea)
    d.text((110, 535), "PMID  A  ·  Results", font=fS, fill=muted)
    d.text((110, 570), "体外转化句", font=fB, fill=ink)
    d.text((110, 640), "claim_id", font=fS, fill=muted)

    box(d, (400, 470, 720, 700), "white", sea, 12)
    d.text((420, 490), "EvidenceClaim 2", font=fH, fill=sea)
    d.text((420, 535), "PMID  B  ·  Discussion", font=fS, fill=muted)
    d.text((420, 570), "独立重复", font=fB, fill=ink)
    d.text((420, 640), "claim_id", font=fS, fill=muted)

    d.line((360, 430, 225, 470), fill=green, width=2)
    d.line((360, 430, 560, 470), fill=green, width=2)
    d.text((90, 730), "化学检查作用于 Event 的 S/P 规范化、", font=fS, fill=ink)
    d.text((90, 758), "状态和 chemical consistency 判定；", font=fS, fill=ink)
    d.text((90, 786), "Claim 原文保持不可改写。", font=fS, fill=ink)

    box(d, (70, 840, 746, 1200), (255, 251, 235), (217, 119, 6), 14)
    d.text((94, 865), "空字段语义（不得混用）", font=fH, fill=gold)
    lines = [
        "not_reported    原文未提及该角色",
        "unresolved      原文承认中间体未知",
        "not_applicable  该字段对该事件不适用",
        "parsing_failure 技术解析失败（不得冒充未知）",
    ]
    yy = 920
    for line in lines:
        d.text((94, yy), line, font=fB, fill=ink)
        yy += 52
    d.text((94, 1125), "只有 unresolved / not_reported 可作为知识状态发布。", font=fS, fill=gold)
    d.text((94, 1170), "计数见图2 / release_manifest；本栏不报数量。", font=fS, fill=muted)

    # B positive example
    x0 = 812
    box(d, (846, 160, 1522, 520), (240, 253, 246), green, 16)
    d.text((870, 180), "Gold 正例", font=fH, fill=green)
    d.text((870, 230), "CYP76AH15  +  miltiradiene", font=fH, fill=ink)
    d.text((870, 275), "→  ferruginol", font=fH, fill=ink)
    d.text((870, 340), "E、S、P 明确", font=fB, fill=ink)
    d.text((870, 380), "原文转化句支持一步关系", font=fB, fill=ink)
    d.text((870, 420), "实验体系明确；结构可解析", font=fB, fill=ink)
    d.text((870, 460), "化学断言卡无硬冲突  →  Gold", font=fB, fill=green)

    box(d, (846, 560, 1522, 1200), "white", green, 16)
    d.text((870, 585), "Gold 可执行条件（须同时满足）", font=fH, fill=green)
    gold_rules = [
        "1. E、S、P 均非空且身份明确",
        "2. 原文支持一步 E–S–P，而非终产物关联",
        "3. 实验体系 O 明确（物种或重组体系）",
        "4. S 与 P 结构可解析（非 parsing_failure）",
        "5. 化学断言卡无硬冲突（非 FAIL）",
        "6. 至少一条 EvidenceClaim 证据充分",
    ]
    yy = 650
    for line in gold_rules:
        d.text((870, yy), line, font=fB, fill=ink)
        yy += 70

    # C unresolved
    x0 = 1588
    box(d, (1622, 160, 2328, 560), (254, 242, 242), red, 16)
    d.text((1646, 180), "禁止写入的补全", font=fH, fill=red)
    d.text((1646, 235), "文献：CYP + A，共表达检测到 D", font=fB, fill=ink)
    d.text((1646, 280), "B、C 未鉴定", font=fB, fill=ink)
    d.text((1646, 340), "✗   A  —CYP→  D     （通路补全）", font=fH, fill=red)
    d.text((1646, 420), "No pathway-based completion", font=fH, fill=red)
    d.text((1646, 470), "簇终产物不得回填为一步产物。", font=fB, fill=ink)

    box(d, (1622, 600, 2328, 1200), (255, 247, 237), gold, 16)
    d.text((1646, 625), "数据库语义", font=fH, fill=gold)
    d.text((1646, 690), "E  +  S  →  unresolved", font=fH, fill=ink)
    d.text((1646, 750), "P.status = unresolved", font=fB, fill=ink)
    d.text((1646, 800), "Q = Silver（发布域）", font=fB, fill=ink)
    d.text((1646, 850), "D 只留在 EvidenceClaim", font=fB, fill=ink)
    d.text((1646, 900), "（共表达观测），不进入 Event.P", font=fB, fill=ink)
    d.text((1646, 980), "福斯柯林案例（图5）验证本原则，", font=fS, fill=muted)
    d.text((1646, 1020), "不是额外的特殊规则。", font=fS, fill=muted)
    d.text((1646, 1100), "parsing_failure ≠ unresolved", font=fB, fill=red)

    img.save(OUT, "PNG")
    print("wrote", OUT, img.size)


if __name__ == "__main__":
    main()
