-- Add a PDF outline (bookmark) entry for every slide (level-3 header) in beamer output.
-- Uses hyperref's \pdfbookmark primitive (the bookmark package's \bookmark crashes xelatex
-- on this document). level=4 -> outline level 3 (below sections and subsections).
local function esc(s)
  local map = { ["\\"] = "\\textbackslash{}", ["&"] = "\\&", ["%"] = "\\%", ["#"] = "\\#", ["_"] = "\\_",
                ["$"] = "\\$", ["{"] = "\\{", ["}"] = "\\}", ["~"] = "\\textasciitilde{}", ["^"] = "\\textasciicircum{}" }
  return (s:gsub("[%\\&%%#_%$%{%}~^]", map))
end

local counter = 0

function Header(h)
  if h.level == 3 then
    local id = h.identifier:gsub("[^%w%-]", "")
    if id == "" then
      counter = counter + 1
      id = "slide" .. counter
    end
    local title = esc(pandoc.utils.stringify(h.content))
    return { h, pandoc.RawBlock("latex", "\\pdfbookmark[4]{" .. title .. "}{" .. id .. "}") }
  end
  return nil
end
