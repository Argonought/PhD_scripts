#function to calculate the mean of a vector in a window
#size of your choosing, and step size
#Modified so that the mean is calculated symetrically
#around the element of the vector
slidemean <- function(data, window, step){
  total <- length(data)
  spots <- seq(from=1, to=(total), by=step)
  result <- vector(length = length(spots))
  #find number of spots in window
  fit <- round(window/step+0.00000001)
  if (fit == 0){
    fit = 1
  }
  if (spots[fit] < window){
    fit = fit +1
  }
  #Calculating mean from start of vector to window height
  for(i in 1:fit){
    result[i] <- mean(data[1:(spots[i]+window)])
  }
  #Calculating mean symetrically around element in vector
  for(i in (fit+1):(length(spots)-fit)){
    result[i] <- mean(data[(spots[i]-window):(spots[i]+window)])
  }
  #Calculating mean when windo extends beyond vector
  for(i in (length(spots)-fit+1):length(spots)){
    result[i] <- mean(data[(spots[i]-window):(length(data))])
  }
  return(result)
}