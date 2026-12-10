-- Read each vignette separately so repeated headings such as "Jacobian" keep
-- distinct destinations in the book. Each chapter overview gives its reading order.
local chapters = {
  {"pipeline.qmd", "The fitting pipeline"},
  {"manifolds/manifolds.qmd", "Manifolds"},
  {"transformations/transformations.qmd", "Transformations"},
  {"estimators/estimators.qmd", "Estimators"},
  {"optimization/optimization.qmd", "Optimization methods"},
  {"vcov.qmd", "Variance–covariance matrices and standard errors"}
}

local function anchor(file)
  return "doc-" .. file:gsub("%.qmd$", ""):gsub("/", "-")
end

local function relative_to(file, target)
  if target:sub(1, 1) == "/" then return target:sub(2) end
  local parts = {}
  local path = (file:match("^(.*/)") or "") .. target
  for part in path:gmatch("[^/]+") do
    if part == ".." then
      if #parts > 0 and parts[#parts] ~= ".." then table.remove(parts)
      else table.insert(parts, part) end
    elseif part ~= "." then
      table.insert(parts, part)
    end
  end
  return table.concat(parts, "/")
end

function Reader(sources)
  local pages, used, contents = {}, {}, pandoc.Blocks{}
  local anchors, references = {}, {}
  local function register(id)
    assert(not anchors[id], "Duplicate PDF anchor: " .. id)
    anchors[id] = true
    return id
  end

  for _, source in ipairs(sources) do
    local file = source.name:gsub("\\", "/")
    local doc = pandoc.read(source.text, "markdown")
    local links = pandoc.List{}
    local function prepare(el)
      if el.identifier and el.identifier ~= "" then
        el.identifier = register(anchor(file) .. "--" .. el.identifier)
      end
      if el.t == "Link" and not el.target:match("^%a[%w+.-]*:") and not el.target:match("^//") then
        local path, fragment = el.target:match("^([^#]*)#?(.*)$")
        if path:match("%.qmd$") or (path == "" and fragment ~= "") then
          local function decode(hex) return string.char(tonumber(hex, 16)) end
          path = path:gsub("%%(%x%x)", decode)
          fragment = fragment:gsub("%%(%x%x)", decode)
          local target = path == "" and file or relative_to(file, path)
          links:insert(target)
          local id = anchor(target)
          if fragment ~= "" then id = id .. "--" .. fragment end
          references[id] = file .. " -> " .. el.target
          el.target = "#" .. id
        end
      elseif el.t == "Image" and not el.src:match("^[/#]") and not el.src:match("^%a[%w+.-]*:") then
        el.src = relative_to(file, el.src)
      elseif el.t == "Table" then
        local widths = ({[2] = {0.34, 0.66}, [3] = {0.29, 0.36, 0.35}})[#el.colspecs]
        if widths then
          local columns = el.colspecs
          for i, width in ipairs(widths) do columns[i][2] = width end
          el.colspecs = columns
        end
      end
      return el
    end
    pages[file] = {doc = doc:walk({traverse = "topdown", Inline = prepare, Block = prepare}), links = links}
    register(anchor(file))
  end

  for _, chapter in ipairs(chapters) do
    local index, title = chapter[1], chapter[2]
    assert(pages[index], "Missing chapter overview: " .. index)
    local directory = index:match("^(.+/)")
    local function append(file)
      if used[file] then return end
      used[file] = true
      local doc = assert(pages[file], "Missing vignette: " .. file).doc
      local heading = assert(doc.meta.title, "Missing title: " .. file)
      if file == index then
        contents:insert(pandoc.Header(1, title, anchor(file)))
        contents:insert(pandoc.Para(pandoc.Emph(heading)))
      else
        contents:insert(pandoc.Header(2, heading, anchor(file)))
      end
      if directory then
        doc = doc:walk({Header = function(h)
          h.level = h.level + 1
          if file == index then h.classes:extend({"unnumbered", "unlisted"}) end
          return h
        end})
      end
      contents:extend(doc.blocks)
    end
    append(index)
    if directory then
      for _, file in ipairs(pages[index].links) do
        if file:sub(1, #directory) == directory then append(file) end
      end
      -- Include new pages even before they are linked from the overview.
      for _, source in ipairs(sources) do
        local file = source.name:gsub("\\", "/")
        if file:sub(1, #directory) == directory then append(file) end
      end
    end
  end
  for file in pairs(pages) do assert(used[file], "No chapter for " .. file) end
  for id, link in pairs(references) do assert(anchors[id], "Broken vignette link: " .. link) end
  return pandoc.Pandoc(contents)
end
