// UI components of the SourceEstimation.jl documentation (HTML target).
// Styles live in theme/css/sourceestimation.css.

#let bm(x) = $bold(upright(#x))$
#let sf(x) = $sans(upright(#x))$

// Generic HTML element with an optional class. Outside of the HTML target (e.g. the query pass of Calepin, which collects the labels and headings of the page), the body is returned
// as is, so that the labels and headings it contains are not lost.
#let el(tag, class: none, attrs: (:), body) = context {
  if target() == "html" {
    let a = attrs
    if class != none { a.insert("class", class) }
    html.elem(tag, attrs: a, body)
  } else {
    body
  }
}

// <div class="…"> with an optional inline style
#let _div(class, body, style: none) = el("div", class: class,
  attrs: if style != none { (style: style) } else { (:) }, body)

// Julia colors, used for icons and badges
#let julia = (
  blue: "#4063D8",
  green: "#389826",
  purple: "#9558B2",
  red: "#CB3C33",
)

// VitePress-like hero: name, text, tagline, action buttons and image
#let hero(name: none, text: none, tagline: none, actions: (), image: none, install: none) = {
  html.elem("section", attrs: (class: "se-hero"))[
    #_div("se-hero-main")[
      #html.elem("h1", attrs: (class: "se-hero-name"))[#name]
      #html.elem("p", attrs: (class: "se-hero-text"))[#text]
      #html.elem("p", attrs: (class: "se-hero-tagline"))[#tagline]
      #_div("se-hero-actions")[
        #for a in actions {
          html.elem("a", attrs: (
            class: "landing-button " + if a.at("primary", default: false) { "landing-button-primary" } else { "landing-button-secondary" },
            href: a.href,
          ))[#a.label]
        }
      ]
      #if install != none {
        html.elem("div", attrs: (class: "se-install"))[
          #html.elem("span", attrs: (class: "se-prompt"))[pkg>]
          #html.elem("span")[#install]
        ]
      }
    ]
    #_div("se-hero-image")[
      #html.elem("img", attrs: (src: image, alt: "SourceEstimation.jl logo"))
    ]
  ]
}

// Feature card: icon (emoji or text), title, details, optional link and icon color
#let card(icon: none, title: none, color: julia.blue, href: none, body) = {
  let inner = _div("se-card", style: "--se-icon: " + color + ";")[
    #if icon != none { _div("se-card-icon")[#icon] }
    #html.elem("p", attrs: (class: "se-card-title"))[#title]
    #html.elem("p", attrs: (class: "se-card-details"))[#body]
  ]
  if href != none {
    html.elem("a", attrs: (class: "se-card-link", href: href), inner)
  } else {
    inner
  }
}

// Grid of feature cards (3 columns on the landing page)
#let features(..cards) = _div("se-features")[#cards.pos().join()]

// Grid of "next steps" cards, inside regular pages
#let next-steps(..cards) = _div("se-next")[#cards.pos().join()]

// Two-column layout
#let split(..cols) = _div("se-split")[#cols.pos().map(c => _div("se-split-col")[#c]).join()]

// Small colored pills
#let badge(body, color: julia.blue) = html.elem("span", attrs: (class: "se-badge", style: "--se-icon: " + color + ";"))[#body]
#let badges(..items) = _div("se-badges")[#items.pos().join()]

// "In this tutorial" box, at the top of a tutorial: what is learned, prerequisites and duration (each item optional)
#let tutorial-info(learn: none, prerequisites: none, duration: none, title: [In this tutorial]) = {
  let items = ()
  if learn != none { items.push([*You will learn* #learn]) }
  if prerequisites != none { items.push([*Prerequisites*: #prerequisites]) }
  if duration != none { items.push([*Duration*: #duration]) }
  _div("se-info")[
    #_div("se-info-title")[#title]
    #_div("se-info-body")[#list(..items)]
  ]
}

// Lead paragraph of a section
#let lead(body) = html.elem("p", attrs: (class: "se-section-lead"))[#body]

// ---------------------------------------------------------------------------
// Equations in HTML pages. Use in a page: #show: math-html
//  - block equations are rendered by Typst as SVG (exact layout, numbering
//    included), wrapped in <div class="mx-equation"> so the theme can centre them;
//  - inline equations stay MathML. Typst emits combining marks (U+0307,
//    U+0308…) for dot(), dot.double()…, which browsers draw misplaced, so they
//    are swapped for the spacing variants, which MathML positions correctly.
// ---------------------------------------------------------------------------
#let _spacing-accents = (
  "\u{300}": $\u{60}$,   // grave
  "\u{301}": $\u{B4}$,   // acute
  "\u{302}": $\u{2C6}$,  // hat (U+0302 picks a wide, stretched variant in STIX Two Math)
  "\u{303}": $\u{2DC}$,  // tilde
  "\u{304}": $\u{AF}$,   // macron
  "\u{306}": $\u{2D8}$,  // breve
  "\u{307}": $\u{2D9}$,  // dot
  "\u{308}": $\u{A8}$,   // dot.double
  "\u{30A}": $\u{2DA}$,  // circle
  "\u{30C}": $\u{2C7}$,  // caron
)

#let math-font = "STIX Two Math"

// Calligraphic letters (`cal(…)`) of New Computer Modern Math, the rest of the equations being in STIX Two Math. Bound here, this `cal` shadows the built-in one in every page importing ui.typ:
//  - block equations (SVG): the letter is drawn by Typst with New Computer Modern Math (embedded in Typst);
//  - inline equations (MathML): the browser takes the calligraphic letters from a subset of New Computer Modern Math (assets/fonts/SECalligraphic-Regular.woff2), see _math-font-face.
//    Typst writes `cal` as the script letter followed by the variation selector U+FE00 (chancery form), which Chromium (VS Code's browser) does not apply. In the subset, the script capitals are therefore mapped directly to their chancery glyphs and the variation-sequence table is removed: the result no longer depends on the browser (the roundhand forms of `scr` are not available inline). Bump `?v=` in the URL below when the font changes.
#let cal-font = "New Computer Modern Math"
#let cal(body) = text(font: cal-font, std.math.cal(body))

// URL prefix from the current page back to the site root (same logic as
// Calepin's runtime, which cannot be imported from a helper module).
#let _site-root() = {
  let override = sys.inputs.at("calepin-site-root", default: "")
  if override != "" { return override }
  let href = sys.inputs.at("calepin-current-href", default: "")
  let depth = href.split("/").filter(part => part != "").len() - 1
  if depth <= 0 { "" } else { "../" * depth }
}

// Web font of the inline (MathML) equations. The theme CSS is inlined in every
// page, so a relative URL in it would depend on the depth of the page: the
// @font-face is emitted here, with the path resolved by Calepin for this page.
#let _math-font-face() = context {
  if target() == "html" {
    let root = _site-root() + "assets/fonts/"
    // "SE Math": STIX Two Math, except for the calligraphic letters (script blocks, letterlike script capitals, variation selectors), taken from the New Computer Modern Math subset
    let cal-range = "U+1D49C-1D503, U+210A-210B, U+2110, U+2112, U+211B, U+212C, U+212F-2131, U+2133-2134, U+FE00-FE01"
    el("style", "@font-face { font-family: \"STIX Two Math\"; src: local(\"STIX Two Math\"), local(\"STIXTwoMath-Regular\"), url(\"" + root + "STIXTwoMath-Regular.woff2\") format(\"woff2\"); font-display: swap; }\n"
      + "@font-face { font-family: \"SE Math\"; src: local(\"STIX Two Math\"), local(\"STIXTwoMath-Regular\"), url(\"" + root + "STIXTwoMath-Regular.woff2\") format(\"woff2\"); font-display: swap; }\n"
      + "@font-face { font-family: \"SE Math\"; src: url(\"" + root + "SECalligraphic-Regular.woff2?v=2\") format(\"woff2\"); unicode-range: " + cal-range + "; font-display: swap; }")
  }
}

// Fences of the inline (MathML) equations. Browsers stretch the fences (parentheses, brackets, bars) to the height of their content, and with the large ascent/descent of the math italic letters they pick an enlarged glyph with wide side bearings, which looks like spaces around the content: (μ, Σ) → ( μ, Σ ). Typst cannot emit `stretchy="false"`, so this script sets it, except when the fence encloses tall content (fraction, limits, root, matrix), where stretching is needed.
#let _fence-script = "document.addEventListener('DOMContentLoaded', function () {
  var fences = '()[]{}|‖⟨⟩⌊⌋⌈⌉';
  var tall = 'mfrac, munder, mover, munderover, msqrt, mroot, mtable';
  document.querySelectorAll('math mo').forEach(function (mo) {
    if (fences.indexOf(mo.textContent.trim()) < 0) return;
    var row = mo.parentElement;
    if (row && !row.querySelector(tall)) mo.setAttribute('stretchy', 'false');
  });
});"

#let _math-fences() = context {
  if target() == "html" { el("script", _fence-script) }
}

// ---------------------------------------------------------------------------
// Tables in HTML pages. Typst's HTML export ignores the `columns` and `align`
// parameters of `table`: the rule `_html-table` (applied by math-html) rebuilds
// the table as an HTML table and writes the horizontal alignment of each cell.
// A table with sized columns (`fr`, fixed sizes) is laid out as a CSS grid, whose
// tracks have the same meaning as Typst's; with `auto` columns only, the browser's
// table layout is kept. Styling: `table.se-grid-table` in sourceestimation.css.
// ---------------------------------------------------------------------------

// CSS grid track of a Typst column size (needs context for lengths in em)
#let _css-track(c) = {
  if c == auto { "auto" }
  else if type(c) == fraction { str(c / 1fr) + "fr" }
  else if type(c) == length { str(c.to-absolute().pt()) + "pt" }
  else if type(c) == ratio { str(c / 1%) + "%" }
  else if type(c) == relative {
    "calc(" + str(c.ratio / 1%) + "% + " + str(c.length.to-absolute().pt()) + "pt)"
  } else { "auto" }
}

// CSS text-align of the horizontal component of an alignment (none if unset)
#let _css-halign(a) = {
  if a == auto or a == none { return none }
  let h = if a.axis() == none { a.x } else if a.axis() == "horizontal" { a } else { none }
  if h == left or h == start { "left" }
  else if h == center { "center" }
  else if h == right or h == end { "right" }
  else { none }
}

#let _html-table(it) = {
  let cols = if type(it.columns) == int { range(it.columns).map(_ => auto) }
    else if type(it.columns) == array and it.columns.len() > 0 { it.columns }
    else { (auto,) }
  let n = cols.len()
  let fill = cols.any(c => type(c) in (fraction, ratio, relative))
  // Only tables with sized columns become grids: for `auto` columns, the native table layout
  // of the browser shares the width according to the content, better than a grid does
  let grid = cols.any(c => c != auto)
  // Alignment of the cell (x, y): cell override, else the table's `align`
  let cell-align(cell-al, x, y) = {
    if cell-al != auto { return cell-al }
    let al = it.align
    if type(al) == array { al.at(calc.rem(x, al.len())) }
    else if type(al) == function { al(x, y) }
    else { al }
  }
  // Rows of a region (header or body): cells grouped every n columns, colspans counted
  let rows(cells, tag, y0) = {
    let out = ()
    let row = ()
    let x = 0
    let y = y0
    for c in cells {
      if c.func() in (table.hline, table.vline) { continue }
      let (body, span, cal) = if c.func() == table.cell { (c.body, c.at("colspan", default: 1), c.at("align", default: auto)) }
        else { (c, 1, auto) }
      let attrs = (:)
      let styles = ()
      let ta = _css-halign(cell-align(cal, x, y))
      if ta != none { styles.push("text-align: " + ta) }
      if span > 1 { styles.push("grid-column: span " + str(span)) }
      if styles.len() > 0 { attrs.insert("style", styles.join("; ")) }
      row.push(html.elem(tag, attrs: attrs, body))
      x += span
      if x >= n {
        out.push(html.elem("tr", row.join()))
        row = ()
        x = 0
        y += 1
      }
    }
    if row.len() > 0 { out.push(html.elem("tr", row.join())) ; y += 1 }
    (out, y)
  }
  let headers = it.children.filter(c => c.func() == table.header)
  let cells = it.children.filter(c => c.func() not in (table.header, table.footer))
  let (head, y1) = rows(headers.map(h => h.children).flatten(), "th", 0)
  let (body, _) = rows(cells, "td", y1)
  html.elem("table",
    attrs: if grid {(
      class: "se-grid-table" + if fill { " se-grid-fill" } else { "" },
      style: "grid-template-columns: " + cols.map(_css-track).join(" "),
    )} else { (:) },
    {
      if head.len() > 0 { html.elem("thead", head.join()) }
      html.elem("tbody", body.join())
    })
}

#let math-html(body) = {
  // Font of the SVG equations (Typst draws the glyphs, so it only has to be installed where `calepin compile` runs). Inline MathML uses the web font declared by _math-font-face.
  show math.equation: set text(font: math-font)
  show math.equation.where(block: true): it => context {
    if target() != "html" { return it }
    if it.numbering == none {
      el("div", class: "mx-equation", html.frame(it))
    } else {
      // The frame is as wide as the equation: render the number outside of it,
      // so that the theme can align it on the right of the column.
      let num = numbering(it.numbering, ..counter(math.equation).at(it.location()))
      el("div", class: "mx-equation mx-numbered")[
        #el("span", class: "mx-eq-body",
          html.frame(math.equation(block: true, numbering: none, it.body)))
        #el("span", class: "mx-eq-num")[#num]
      ]
    }
  }
  show math.accent: it => context {
    if target() == "html" and it.accent in _spacing-accents {
      html.elem("mover", attrs: (accent: "true"),
        { it.base; _spacing-accents.at(it.accent) })
    } else { it }
  }
  // Not math, but this is the rule every page applies: table captions go above
  // the table, as is customary in scientific writing (the HTML export emits the
  // <figcaption> before the <table>).
  show figure.where(kind: table): set figure.caption(position: top)
  // Columns and alignment of the tables (ignored by the HTML export otherwise)
  show table: it => context { if target() == "html" { _html-table(it) } else { it } }
  _math-font-face()
  _math-fences()
  body
}
