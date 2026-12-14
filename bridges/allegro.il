;; Experimental read-only Allegro route export. Load this file with skill load.
;; Supply a new output filename and an explicit list of net names.
procedure(oemlExport(filename names)
  let((stream units count pt1 pt2)
    units = car(axlDBGetDesignUnits())
    count = 0
    when(isFile(filename) error("Choose a new output filename.\n"))
    stream = outfile(filename)
    unless(stream error("Cannot create output file.\n"))
    fprintf(stream "OpenEMLab,1,%s\n" units)
    foreach(n axlDBGetDesign()->nets
      when(member(n->name names)
        foreach(b n->branches
          foreach(obj b->children
            cond(
              (obj->objType == "path"
                unless(obj->segments
                  fprintf(stream "unsupported,%L,emptyPath\n" n->name)
                  count = count + 1
                )
                foreach(seg obj->segments
                  if(seg->objType == "line" then
                    pt1 = car(seg->startEnd)
                    pt2 = cadr(seg->startEnd)
                    fprintf(stream "line,%L,%L,%.10f,%.10f,%.10f,%.10f,%.10f\n"
                      n->name obj->layer seg->width
                      xCoord(pt1) yCoord(pt1) xCoord(pt2) yCoord(pt2))
                  else
                    fprintf(stream "unsupported,%L,%L\n" n->name seg->objType)
                  )
                  count = count + 1
                )
              )
              (obj->objType == "pin"
                fprintf(stream "pin,%L,%L,%L,%.10f,%.10f\n"
                  n->name obj->component->name obj->number
                  xCoord(obj->xy) yCoord(obj->xy))
                count = count + 1
              )
              (t
                fprintf(stream "unsupported,%L,%L\n" n->name obj->objType)
                count = count + 1
              )
            )
          )
        )
      )
    )
    fprintf(stream "end,%d\n" count)
    close(stream)
    count
  )
)
