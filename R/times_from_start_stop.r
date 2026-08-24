
# extract new event times from data in start-stop format
# NOTE: this function is directly copied from the MatchTime package and
#       should be removed once MatchTime is on CRAN
#' @importFrom data.table :=
#' @importFrom data.table shift
#' @importFrom data.table setkeyv
#' @importFrom data.table as.data.table
#' @importFrom data.table is.data.table
#' @importFrom data.table copy
times_from_start_stop <- function(data, id, name, type, start="start",
                                  stop="stop", time_name="time") {

  .temp_shift <- NULL

  if (!is.data.table(data)) {
    data <- as.data.table(data)
  } else {
    data <- copy(data)
  }

  # coerce to logical if 0/1
  if (is.numeric(data[[name]])) {
    data[, (name) := fifelse(data[[name]]==0, FALSE, TRUE)]
  }

  if (type!="event") {

    setkeyv(data, c(id, start))

    # identify times of new occurrence
    set_shift_by(data, col_in=name, col_out=".temp_shift", type="lag",
                 by=id, fill=FALSE)

    # keep only those rows with new events
    out <- data[.temp_shift==FALSE & get(name)==TRUE
                ][, c(id, start), with=FALSE]
    data[, .temp_shift := NULL]

  } else {
    # simply extract all stop times with name==TRUE
    out <- data[get(name)==TRUE][, c(id, stop), with=FALSE]
  }

  # rename & sort
  colnames(out) <- c(id, time_name)
  setkeyv(out, c(id, time_name))

  return(out)
}
